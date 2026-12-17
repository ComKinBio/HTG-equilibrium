"""
Build `PlotSpec`s for the Results tab from result tables (Python: htg/plotbuild.py).

Every builder takes `tables` (a `RunTables`, or anything with the `DataTable`s
`summary`, `species` and `phases`) and `PlotOptions`. Temperatures and pressures
in the options are in case-file units (°C, bar); axis values and texts are in
the display units `t_unit` and `p_unit`.
"""
module PlotBuild

using ..HTGEquilibrium: DataTable, OrderedDict, Units
import ..Quantities as Q
using ..PlotSpecs

const PLOTS = OrderedDict("total" => "Amount, all phases together", "phases" => "Amount in each phase",
                          "gas" => "Gas composition", "cge" => "Carbon gasification efficiency",
                          "carbon" => "Carbon in each phase", "map" => "T–P map")
const AMOUNT_PLOTS = ("total", "phases")
const SPECIES_PLOTS = ("total", "phases", "gas")
const PANEL_ORDER = ("gas", "aqueous", "solid", "organic_liquid")
const PHASE_TITLES = Dict("gas" => "Gas", "aqueous" => "Aqueous", "solid" => "Solid", "organic_liquid" => "Organic liquid")
const PHASE_COLOURS = Dict("gas" => 0, "aqueous" => 1, "organic_liquid" => 2, "solid" => 3)
const LARGEST = 8
"""Values at or below this are not drawn on log axes."""
const LOG_FLOOR = 1e-8
"""A phase line in "Carbon in each phase" needs more than this [%] (noise ~1e-7)."""
const SHOWN = 1e-6
const NO_POINTS = "No points solved yet."
const CGE_ITEM = "gas_carbon_percent"

"""Measured (reference) data: a table T_C [, P_bar] + "phase:species" columns, its unit and label."""
@kwdef struct Measured
    table::DataTable
    quantity::String = "mol_per_kg_dry_feed"
    label::String = "Measured"
end

"""
Choices of the Results tab's settings panel.

- `x_axis`: "T" or "P"; `fixed`: value of the other one (°C or bar; `nothing` = the first)
- `amount`: "mol" or "g"; `basis`: "total", "dry" or "daf"; `s`, `a`: see `Quantities`
- `species`: the species to draw (`nothing` = the largest 8); water only with `include_water`
- `composition`: "mol" or "mass" (gas composition); `exclude_water` for dry gas
- `map_item`: item of the T–P map (see `map_items`)
- `cutoff_C`: the case's aqueous cut-off, marked on temperature axes
- `colours`: {species => palette index} (`nothing` = `run_colours`)
- `t_unit`, `p_unit`: display units (keys of `Units`)
"""
@kwdef struct PlotOptions
    x_axis::String = "T"
    fixed::Union{Nothing,Float64} = nothing
    amount::String = "mol"
    basis::String = "dry"
    s::Union{Nothing,Float64} = nothing
    a::Float64 = 0.0
    species::Union{Nothing,Vector{String}} = nothing
    include_water::Bool = false
    log::Bool = false
    composition::String = "mol"
    exclude_water::Bool = false
    map_item::String = CGE_ITEM
    cutoff_C::Union{Nothing,Float64} = nothing
    measured::Union{Nothing,Measured} = nothing
    colours::Union{Nothing,OrderedDict{String,Int}} = nothing
    t_unit::String = "C"
    p_unit::String = "bar"
end

x_column(o::PlotOptions) = o.x_axis == "T" ? "T_C" : "P_bar"
fixed_column(o::PlotOptions) = o.x_axis == "T" ? "P_bar" : "T_C"
unit(o::PlotOptions, column) = column == "T_C" ? o.t_unit : o.p_unit
"""A value in °C or bar in the display unit."""
convert_(o::PlotOptions, column, value) = Float64(Units.from_file(value, unit(o, column)))
""""240 bar" in the display unit."""
value_text(o::PlotOptions, column, value) = "$(Units.display(value, unit(o, column))) $(Units.label(unit(o, column)))"
axis_label(o::PlotOptions, column) = "$(column == "T_C" ? "Temperature" : "Pressure") [$(Units.label(unit(o, column)))]"

# ---------------------------------------------------------------- helpers for the settings panel
"""
{species => palette index} for one run, the same in every plot and panel:
ordered by the largest total amount (all phases), water last.
"""
function run_colours(species::DataTable)
    total = OrderedDict{Tuple{Float64,Float64,String},Float64}()
    for (T, P, name, v) in zip(Q.floats(species, "T_C"), Q.floats(species, "P_bar"), Q.texts(species, "species"), Q.floats(species, "mol_per_mol_C"))
        total[(T, P, name)] = get(total, (T, P, name), 0.0) + v
    end
    peak = OrderedDict{String,Float64}()
    for ((_, _, name), v) in total
        peak[name] = max(get(peak, name, -Inf), v)
    end
    names = sort!(collect(keys(peak)); by=k -> -peak[k], alg=MergeSort)
    return assign_colours([filter(!=(Q.WATER), names); filter(==(Q.WATER), names)])
end

"""Species with an amount somewhere in the run, in colour order."""
function species_choices(species::DataTable, colours=run_colours(species))
    present = Set(s for (_, s) in Q.present_species(species))
    return [s for s in keys(colours) if s in present]
end

"""The T–P map needs at least 2 temperatures and 2 pressures."""
map_available(summary::DataTable) = length(Q.grid_values(summary, "T_C")) >= 2 && length(Q.grid_values(summary, "P_bar")) >= 2

"""The value (°C or bar) of the quantity held fixed: the chosen one, else the run's first; `nothing` without points."""
function fixed_value(tables, o::PlotOptions)
    o.fixed === nothing || return o.fixed
    values = Q.grid_values(tables.summary, fixed_column(o))
    return isempty(values) ? nothing : first(values)
end

_phase_title(phase) = get(PHASE_TITLES, phase, phase)

"""Choices of the T–P map: {item => label}."""
function map_items(tables, amount="mol", basis="dry")
    items = OrderedDict(CGE_ITEM => "Carbon gasification efficiency [%]", "gibbs_J_per_mol_C" => "Gibbs energy [J / mol C]")
    for p in PANEL_ORDER
        items["carbon:$p"] = "Carbon in $(lowercase(PHASE_TITLES[p])) [% of feed carbon]"
    end
    for (phase, name) in sort!(Q.present_species(tables.species))
        items["species:$phase:$name"] = "$name, $(lowercase(_phase_title(phase))) [$(Q.amount_unit(amount, basis))]"
    end
    return items
end

"""The long table a species plot draws from."""
function plot_values(kind, tables, o::PlotOptions)
    kind == "total" && return Q.total_amounts(tables.species, o.amount, o.basis, o.s, o.a)
    kind == "phases" && return Q.amounts(tables.species, o.amount, o.basis, o.s, o.a)
    kind == "gas" && return Q.gas_composition(tables.species, o.composition, o.exclude_water)
    throw(ArgumentError("\"$kind\" has no species"))
end

"""
The `n` largest species of the plot at the fixed value (no water): the "Largest 8"
button. With `others` (tables of the same run with other results) the largest in any of them.
"""
function largest_species(kind, tables, o::PlotOptions, n=LARGEST; others=())
    kind in SPECIES_PLOTS || return String[]
    fixed = fixed_value(tables, o)
    long = reduce(vcat, (plot_values(kind, t, o) for t in others); init=plot_values(kind, tables, o))
    return Q.largest(filter(r -> fixed === nothing || Q.same(Q.on(r, fixed_column(o)), fixed), long), n)
end

function _selected(kind, tables, o::PlotOptions)
    names = o.species === nothing ? largest_species(kind, tables, o) : filter(!=(Q.WATER), o.species)
    return o.include_water && !(kind == "gas" && o.exclude_water) ? [names; Q.WATER] : names
end

# ---------------------------------------------------------------- building
"""    build_plot(kind, tables, options=PlotOptions()) -> PlotSpec

One plot type (a key of `PLOTS`)."""
function build_plot(kind, tables, o::PlotOptions=PlotOptions())
    # no solved point (none yet, or all failed): a message instead of empty axes
    Q.n_solved(tables.summary) == 0 &&
        return PlotSpec(; title=PLOTS[kind], panels=[Panel(; empty_message=NO_POINTS)], kind, message=NO_POINTS)
    return _BUILDERS[kind](tables, o)
end

_title(kind, parts...) = join((PLOTS[kind], filter(!isempty, collect(parts))...), " · ")
_colours(tables, o) = o.colours === nothing ? run_colours(tables.species) : copy(o.colours)
_colour!(colours, name) = get!(() -> maximum(values(colours); init=-1) + 1, colours, name)
_log_gaps(y, log) = log ? [v > LOG_FLOOR ? v : NaN for v in y] : y

"""Lines of a profile."""
_series(p::Q.Profile, o::PlotOptions, colours; title=identity) =
    [Series(; x=[convert_(o, x_column(o), v) for v in p.x], y=_log_gaps(y, o.log), name=title(name),
            colour=_colour!(colours, name), key=name) for (name, y) in p.y]

"""Dashed line at the aqueous cut-off on temperature axes, within the plotted range."""
function _cutoff(o::PlotOptions, x)
    (o.x_axis != "T" || o.cutoff_C === nothing || isempty(x)) && return VLine[]
    first(x) <= o.cutoff_C <= last(x) || return VLine[]
    return [VLine(; x=convert_(o, "T_C", o.cutoff_C), label="aqueous removed ≥ $(value_text(o, "T_C", o.cutoff_C))")]
end

"""Markers of the measured data in the amount plots (same colour as the species)."""
function _measured(tables, o::PlotOptions, colours, names, phase=nothing)
    m = o.measured
    m === nothing && return Series[]
    fixed = fixed_value(tables, o)
    groups = OrderedDict{Tuple{String,String},Vector{Q.Amount}}()
    for r in Q.measured_amounts(m.table, m.quantity, tables.species, o.amount, o.basis, o.s, o.a)
        (phase === nothing || r.phase == phase) && r.species in names || continue
        if o.x_axis == "P"
            !isnan(r.P) && Q.same(r.T, fixed) || continue
        else
            isnan(r.P) || Q.same(r.P, fixed) || continue
        end
        push!(get!(groups, (r.phase, r.species), Q.Amount[]), r)
    end
    out = Series[]
    for ((ph, name), part) in groups
        sort!(part; by=r -> Q.on(r, x_column(o)))
        label = phase === nothing ? "$name, $(lowercase(_phase_title(ph))) ($(m.label))" : "$name ($(m.label))"
        push!(out, Series(; x=[convert_(o, x_column(o), Q.on(r, x_column(o))) for r in part],
                          y=_log_gaps([r.value for r in part], o.log), name=label, colour=_colour!(colours, name),
                          key="measured:$ph:$name", marker="square-open", lines=false, measured=true, legend=false))
    end
    # one legend entry for all measured points, in a neutral colour
    isempty(out) || push!(out, Series(; x=Float64[], y=Float64[], name=m.label, colour=NEUTRAL, key="measured",
                                      marker="square-open", lines=false, measured=true))
    return out
end

_one_panel(kind, title, o, y_label, series; vlines=VLine[]) =
    PlotSpec(; title, kind, panels=[Panel(; x_label=axis_label(o, x_column(o)), y_label, series, log=o.log, vlines, key=kind)])

""""Amount, all phases together": each species summed over the phases."""
function amount_total(tables, o::PlotOptions)
    fixed, colours, names = fixed_value(tables, o), _colours(tables, o), _selected("total", tables, o)
    amount = Q.amount_unit(o.amount, o.basis)
    p = Q.profile(plot_values("total", tables, o), tables.summary, x_column(o), fixed, names)
    return _one_panel("total", _title("total", amount, value_text(o, fixed_column(o), fixed)), o, "Amount [$amount]",
                      [_series(p, o, colours); _measured(tables, o, colours, names)]; vlines=_cutoff(o, p.x))
end

"""
"Amount in each phase": 2 × 2 panels. A phase with no amount at any plotted
point gets an empty panel with the message "No <phase> at any point".
"""
function amount_by_phase(tables, o::PlotOptions)
    fixed, colours, names = fixed_value(tables, o), _colours(tables, o), _selected("phases", tables, o)
    amount = Q.amount_unit(o.amount, o.basis)
    long = plot_values("phases", tables, o)
    panels = map(PANEL_ORDER) do phase
        panel = Panel(; title=PHASE_TITLES[phase], x_label=axis_label(o, x_column(o)), y_label="Amount [$amount]", log=o.log, key=phase)
        if Q.phase_is_empty(tables.species, phase, (T, P) -> Q.same(o.x_axis == "T" ? P : T, fixed))
            panel.empty_message = "No $(lowercase(panel.title)) at any point"
            return panel
        end
        part = filter(r -> r.phase == phase, long)
        here = Set(r.species for r in part)
        p = Q.profile(part, tables.summary, x_column(o), fixed, filter(in(here), names))
        panel.series = [_series(p, o, colours); _measured(tables, o, colours, names, phase)]
        phase == "aqueous" && (panel.vlines = _cutoff(o, p.x))
        return panel
    end
    return PlotSpec(; title=_title("phases", amount, value_text(o, fixed_column(o), fixed)), panels=collect(panels),
                    kind="phases", rows=2, cols=2)
end

"""Gas composition in mol % or mass %, optionally without water (dry gas)."""
function gas_composition(tables, o::PlotOptions)
    fixed, names = fixed_value(tables, o), _selected("gas", tables, o)
    percent = o.composition == "mol" ? "mol %" : "mass %"
    p = Q.profile(plot_values("gas", tables, o), tables.summary, x_column(o), fixed, names)
    title = _title("gas", o.exclude_water ? "$percent, dry gas" : percent, value_text(o, fixed_column(o), fixed))
    return _one_panel("gas", title, o, "Gas composition [$percent]", _series(p, o, _colours(tables, o)))
end

"""Carbon gasification efficiency [%] = gas-phase carbon / feed carbon."""
function carbon_gasification_efficiency(tables, o::PlotOptions)
    fixed = fixed_value(tables, o)
    p = Q.profile(Q.summary_values(tables.summary, CGE_ITEM), tables.summary, x_column(o), fixed, ["cge"]; key=_ -> "cge")
    return _one_panel("cge", _title("cge", "%", value_text(o, fixed_column(o), fixed)), o, "$(PLOTS["cge"]) [%]",
                      _series(p, o, OrderedDict("cge" => 0); title=_ -> PLOTS["cge"]))
end

"""Share of feed carbon in each phase [%] (phases that hold carbon)."""
function carbon_in_phases(tables, o::PlotOptions)
    fixed = fixed_value(tables, o)
    p = Q.profile(Q.phase_carbon(tables.phases), tables.summary, x_column(o), fixed, PANEL_ORDER; key=r -> r.phase)
    filter!(((_, y),) -> any(v -> abs(v) > SHOWN, y), p.y)
    return _one_panel("carbon", _title("carbon", "% of feed carbon", value_text(o, fixed_column(o), fixed)), o,
                      "Carbon [% of feed carbon]",
                      _series(p, o, OrderedDict{String,Int}(PHASE_COLOURS); title=_phase_title); vlines=_cutoff(o, p.x))
end

"""Colour map of one item over the temperature-pressure grid; failed points are empty."""
function tp_map(tables, o::PlotOptions)
    summary, item = tables.summary, o.map_item
    Ts, Ps = Q.grid_values(summary, "T_C"), Q.grid_values(summary, "P_bar")
    items = map_items(tables, o.amount, o.basis)
    name, unit_text = rsplit(get(items, item, "$item []"), " ["; limit=2)
    long = if startswith(item, "species:")
        _, phase, species = split(item, ':'; limit=3)
        filter(r -> r.phase == phase && r.species == species, Q.amounts(tables.species, o.amount, o.basis, o.s, o.a))
    elseif startswith(item, "carbon:")
        filter(r -> r.phase == item[length("carbon:")+1:end], Q.phase_carbon(tables.phases))
    else
        Q.summary_values(summary, item)
    end
    z = fill(NaN, length(Ps), length(Ts))
    at(T, P) = (searchsortedfirst(Ps, P), searchsortedfirst(Ts, T))
    for (T, P, ok) in zip(Q.floats(summary, "T_C"), Q.floats(summary, "P_bar"), Q.solved_mask(summary))
        ok && (z[at(T, P)...] = 0.0)
    end
    for r in long
        z[at(r.T, r.P)...] += r.value   # NaN (not solved) stays NaN
    end
    heatmap = Heatmap(; x=[Units.display(T, o.t_unit) for T in Ts], y=[Units.display(P, o.p_unit) for P in Ps], z,
                      colourbar=String(chopsuffix(unit_text, "]")))
    return PlotSpec(; title=_title("map", name), kind="map",
                    panels=[Panel(; x_label=axis_label(o, "T_C"), y_label=axis_label(o, "P_bar"), heatmap, key="map")])
end

# ---------------------------------------------------------------- comparing the results of one run
"""The points [(T_C, P_bar), ...] that lie in the plot, as x values in the display unit."""
function flagged_x(points, tables, o::PlotOptions)
    fixed = fixed_value(tables, o)
    here(T, P) = fixed !== nothing && Q.same(o.x_axis == "T" ? P : T, fixed)
    return Float64[convert_(o, x_column(o), o.x_axis == "T" ? T : P) for (T, P) in points if here(T, P)]
end

"""
    compare_plot(kind, tables, others, points, options; dashes) -> PlotSpec

A plot with several results of one run drawn together (`compare_results`).
`tables` has result A at every point, `others` {label => tables with that result
at `points[label]`}. Results without a point in this plot are left out; the map
shows `tables` only.
"""
function compare_plot(kind, tables, others, points, o::PlotOptions=PlotOptions(); dashes=nothing)
    base = build_plot(kind, tables, o)
    (kind == "map" || !isempty(base.message)) && return base
    flagged = OrderedDict(label => flagged_x(points[label], tables, o) for label in keys(others))
    filter!(((_, xs),) -> !isempty(xs), flagged)
    isempty(flagged) && return base
    plots = OrderedDict(label => build_plot(kind, others[label], o) for label in keys(flagged))
    return dashes === nothing ? compare_results(base, plots, flagged) : compare_results(base, plots, flagged; dashes)
end

const _BUILDERS = Dict("total" => amount_total, "phases" => amount_by_phase, "gas" => gas_composition,
                       "cge" => carbon_gasification_efficiency, "carbon" => carbon_in_phases, "map" => tp_map)

end # module PlotBuild
