# Points with more than one result (Python: gui/multiple_results.py): the dialog
# that shows them, and drawing them together.
#
# Different starting points can end at different minima: results A, B, C, ... by
# increasing Gibbs energy (alternatives.csv). Plots and tables use result A
# unless another one is chosen in the dialog (choices.toml in the run's folder).
# In comparison mode the plots draw the ticked results together instead.

const MULTI_TITLE = "Points with more than one result"
const MULTI_CAPTION = "Different starting points ended at different minima. Plots and tables use the lowest Gibbs energy unless you " *
                      "choose another result. Compare in plots draws the ticked results together, one line style each."
const NOTHING_TO_COMPARE = "Tick at least one result other than A to compare."
const NO_FOLDER = "This run has no results folder, so the choices are not saved."
const DASH_WORDS = Dict("solid" => "solid", "dash" => "dashed", "dot" => "dotted", "dashdot" => "dash-dotted")
const LARGEST_DIFFERENCES = 5

# ---------------------------------------------------------------- the results of a run
"""The points with more than one result and their results, {(T, P) => ["A", "B", ...]}."""
function run_results(t::RunTables)
    out = OrderedDict{Point,Vector{String}}()
    isempty(t.alternatives) && return out
    for (T, P, label) in zip(t.alternatives["T_C"], t.alternatives["P_bar"], Q.texts(t.alternatives, "result"))
        labels = get!(() -> String[], out, (Float64(T), Float64(P)))
        label in labels || push!(labels, label)
    end
    foreach(sort!, values(out))
    return out
end

"""The run was read (again): its points with more than one result. Another run starts without ticks and choices of the last one."""
function read_results!(tab; other)
    tab.results = tab.tables === nothing ? OrderedDict{Point,Vector{String}}() : run_results(tab.tables)
    tab.compared = nothing
    if other || isempty(tab.results)
        tab.comparing = tab.choosing = false
        tab.draft, tab.point = nothing, 1
        empty!(tab.hidden)
    end
    # new points of a running run get their result A
    tab.draft === nothing || (tab.draft = merge(used_results(tab), filter(((p, _),) -> haskey(tab.results, p), tab.draft)))
    return tab
end

"""The result each point uses in plots and tables, {(T, P) => label}, as saved (result A where nothing valid is chosen)."""
function used_results(tab)
    near(a, b) = HTGEquilibrium._isclose_np(a[1], b[1]) && HTGEquilibrium._isclose_np(a[2], b[2])   # as `apply_choices`
    return Dict{Point,String}(map(collect(tab.results)) do (point, labels)
        i = findfirst(p -> near(point, p), collect(keys(tab.tables.choices)))
        label = i === nothing ? "A" : collect(values(tab.tables.choices))[i]
        point => label in labels ? label : "A"
    end)
end

"""One row per result at a point: label, Gibbs energy [J / mol C], above the lowest, gas carbon [%], the starts that found it."""
function point_results(t::RunTables, point)
    alt = t.alternatives
    carbon = haskey(alt, "carbon_mol_per_kg_dry_feed") ? Q.floats(alt, "carbon_mol_per_kg_dry_feed") : nothing
    here = findall(i -> (alt["T_C"][i], alt["P_bar"][i]) == point, 1:nrows(alt))
    lowest = minimum(Float64(alt["gibbs_J_per_mol_C"][i]) for i in here)
    return map(sort!(unique(string(alt["result"][i]) for i in here))) do label
        rows = filter(i -> string(alt["result"][i]) == label, here)
        gibbs = Float64(alt["gibbs_J_per_mol_C"][first(rows)])
        total = carbon === nothing ? 0.0 : sum(carbon[rows])
        gas = total > 0 ? 100 * sum(carbon[i] for i in rows if alt["phase"][i] == "gas"; init=0.0) / total : NaN
        starts = haskey(alt, "start_labels") ? Q.texts(alt, "start_labels")[first(rows)] : ""
        (; label, gibbs, above=gibbs - lowest, gas, n_starts=Int(alt["n_starts"][first(rows)]), starts)
    end
end

"""
The `n` (phase, species) whose amounts differ most between the results at a
point, largest difference first: [(name = "Gas · methane", values = [one per result])].
"""
function largest_differences(t::RunTables, point, o::PB.PlotOptions=PB.PlotOptions(), n=LARGEST_DIFFERENCES)
    labels = [r.label for r in point_results(t, point)]
    values_ = OrderedDict{Tuple{String,String},Vector{Float64}}()
    # one amount per row of the table, in its order
    for (r, label) in zip(Q.amounts(t.alternatives, o.amount, o.basis, o.s, o.a), Q.texts(t.alternatives, "result"))
        (r.T, r.P) == point || continue
        v = get!(() -> zeros(length(labels)), values_, (r.phase, r.species))
        v[findfirst(==(label), labels)] += isnan(r.value) ? 0.0 : r.value
    end
    spread(v) = maximum(v) - minimum(v)
    largest = sort!([k for (k, v) in values_ if spread(v) > 0]; by=k -> -spread(values_[k]), alg=MergeSort)
    return [(name="$(get(PB.PHASE_TITLES, phase, phase)) · $name", values=values_[(phase, name)]) for (phase, name) in first(largest, n)]
end

# ---------------------------------------------------------------- comparing
"""The points where each other result is drawn when comparing, {"B" => points, ...} (the ticked ones)."""
function compared_points(tab)
    out = OrderedDict{String,Vector{Point}}()
    for (point, labels) in tab.results, label in labels
        label == "A" || (point, label) in tab.hidden || push!(get!(() -> Point[], out, label), point)
    end
    return sort!(out)
end

"""{result => line style} when comparing; the same at every pressure or temperature."""
compared_dashes(tab) = Dict(label => PS.result_dash(i + 1) for (i, label) in enumerate(keys(compared_points(tab))))

"""
(tables, {result => tables}) the plot is drawn from: the run's tables, or when
comparing those of result A and of each ticked result. The map shows one result.
"""
function drawn_tables(tab)
    (tab.comparing && tab.kind != "map") || return tab.tables, OrderedDict{String,RunTables}()
    points = compared_points(tab)
    if tab.compared === nothing || tab.compared.points != points
        tab.compared = (; points, base=with_choices(tab.tables, Dict()),
                        others=OrderedDict{String,RunTables}(l => with_choices(tab.tables, Dict(p => l for p in ps)) for (l, ps) in points))
    end
    return tab.compared.base, tab.compared.others
end

"""Species with an amount in any of the results drawn, in colour order."""
function drawn_species(tab)
    tables, others = drawn_tables(tab)
    present = Set(s for t in (tables, values(others)...) for s in PB.species_choices(t.species, tab.colours))
    return [s for s in keys(tab.colours) if s in present]
end

function start_comparing!(tab)
    if isempty(compared_points(tab))   # the dialog stays open
        notify!(tab, NOTHING_TO_COMPARE, "warning")
    else
        tab.comparing, tab.choosing = true, false
    end
    return tab
end

stop_comparing!(tab) = (tab.comparing = false; tab)

# ---------------------------------------------------------------- the banner
"""The text above the plot: points with more than one result, or what is compared; "" without such points."""
function banner(tab)
    isempty(tab.results) && return ""
    tab.comparing && return comparing_text(tab)
    others = count(!=("A"), values(used_results(tab)))
    return "$(length(tab.results)) of $(plural(nrows(tab.tables.summary), "point")) ended at more than one result (different starting points " *
           "gave different minima). Plots and tables use the lowest Gibbs energy" *
           (others == 0 ? "." : ", except at $(plural(others, "point")) where you chose another result.")
end

function comparing_text(tab)
    tab.kind == "map" && return "The T–P map cannot show several results together. It uses the result chosen at each point."
    o, points = options(tab), compared_points(tab)
    column = PB.fixed_column(o)
    fixed = PB.fixed_value(tab.tables, o)
    here(ps) = filter(p -> Q.same(column == "P_bar" ? p[2] : p[1], fixed), ps)
    all_ = length(unique(Iterators.flatten(values(points))))
    n = length(unique(Iterators.flatten(here.(values(points)))))
    n == 0 && return "The $(plural(all_, "point")) to compare $(all_ == 1 ? "is" : "are") not at $(PB.value_text(o, column, fixed)). " *
                     "Choose another $(column == "P_bar" ? "pressure" : "temperature")."
    dashes = compared_dashes(tab)
    drawn = ["$label ($(DASH_WORDS[dashes[label]]))" for (label, ps) in points if !isempty(here(ps))]
    unticked = any(p -> !isempty(here([p[1]])), tab.hidden)
    return "Comparing results at $(plural(n, "point"))$(n == all_ ? "" : " in this plot ($all_ in the run)"): " *
           join(["A (solid, lowest Gibbs energy)"; drawn], ", ", " and ") *
           (unticked ? ". Elsewhere only result A is drawn." : ". Elsewhere there is only one result.")
end

# ---------------------------------------------------------------- the dialog
"""Open the dialog, at the first point that is in the plot. Choices not applied yet are kept when comparing."""
function open_results!(tab)
    isempty(tab.results) && return tab
    tab.choosing = true
    o = options(tab)
    column, fixed = PB.fixed_column(o), PB.fixed_value(tab.tables, o)
    if !tab.comparing || tab.point > length(tab.results)
        in_plot = findfirst(p -> Q.same(column == "P_bar" ? p[2] : p[1], fixed), collect(keys(tab.results)))
        tab.point = something(in_plot, 1)
    end
    tab.draft === nothing && (tab.draft = used_results(tab))
    return tab
end

"""Close the dialog without applying its choices. Without a ticked result there is nothing left to compare."""
function close_results!(tab)
    tab.choosing, tab.draft = false, nothing
    isempty(compared_points(tab)) && (tab.comparing = false)
    return tab
end

the_point(tab) = collect(keys(tab.results))[tab.point]
pick_point!(tab, i) = (i isa Integer && 1 <= i <= length(tab.results) && (tab.point = i); tab)

"""Choose the result the point uses in plots and tables (applied by `apply_results!`)."""
function use_result!(tab, label)
    point = the_point(tab)
    tab.draft !== nothing && label in tab.results[point] && (tab.draft[point] = label)
    return tab
end

"""Choose the lowest Gibbs energy at every point."""
use_lowest!(tab) = (tab.draft === nothing || map!(_ -> "A", values(tab.draft)); tab)

"""Tick or untick a result of the point for comparing; result A is always drawn."""
function show_result!(tab, label, on)
    key = (the_point(tab), String(label))
    (label == "A" || !(label in tab.results[key[1]])) && return tab
    on === true ? delete!(tab.hidden, key) : push!(tab.hidden, key)
    return tab
end

"""Use the chosen results in plots and tables, and save them in choices.toml."""
function apply_results!(tab)
    tab.draft === nothing && return tab
    choices = OrderedDict(p => tab.draft[p] for p in keys(tab.results))
    folder = tab.tables.path
    if folder === nothing
        notify!(tab, NO_FOLDER)
    else
        try
            mkpath(folder)   # a running run has no folder yet
            write_choices(folder, choices)
        catch exc
            exc isa InterruptException && rethrow()
            notify!(tab, "Could not save the choices: $(one_line(exc)). They are used until the run is read again.", "negative")
        end
    end
    tab.tables = with_choices(tab.tables, choices)
    tab.compared = nothing
    return close_results!(tab)
end

"""What the dialog shows."""
function results_dialog_view(tab)
    (tab.choosing && tab.draft !== nothing && !isempty(tab.results)) || return Dict{String,Any}("open" => false)
    o, point = options(tab), the_point(tab)
    number(v, digits=Units.SIGNIFICANT_FIGURES) = isnan(v) ? "" : Units.format_number(v, nothing, digits)
    differences = largest_differences(tab.tables, point, o)
    return Dict{String,Any}(
        "open" => true, "point" => tab.point,
        "points" => [_d(; value=i, label="$(PB.value_text(o, "T_C", T)) · $(PB.value_text(o, "P_bar", P))", used=tab.draft[(T, P)])
                     for (i, (T, P)) in enumerate(keys(tab.results))],
        "results" => [_d(; label=r.label, gibbs=number(r.gibbs / 1000), above=number(r.above, 4), gas=number(r.gas, 4), n_starts=r.n_starts,
                         starts=r.starts, shown=r.label == "A" || !((point, r.label) in tab.hidden)) for r in point_results(tab.tables, point)],
        "used" => tab.draft[point], "unit" => Q.amount_unit(o.amount, o.basis),
        "differences" => [_d(; name=d.name, values=number.(d.values, 4)) for d in differences],
        "changed" => tab.draft != used_results(tab), "others" => any(!=("A"), values(tab.draft)))
end
