# The Results tab (Python: gui/results_tab.py, gui/save_plot.py): the plots and
# tables of one run, without the page (results_page.jl).
#
# A ResultsTab holds the choices of the settings panel, the run shown and the
# "Save plot" dialog. The page shows `results_view` (the panel), `figure` (the
# plot), `table_view` (one page of one table) and `save_view` (the dialog).

const Q = Quantities
const PB = PlotBuild
const PS = PlotSpecs

const X_AXES = OrderedDict("T" => "Temperature", "P" => "Pressure")
const COMPOSITIONS = OrderedDict("mol" => "mol %", "mass" => "mass %")
const MAP_NEEDS_GRID = "The T–P map needs at least 2 temperatures and 2 pressures."
const CHOOSE_RUN = "Choose a run."
const NO_RUNS = "No runs yet. Add a case to the queue from the Case tab."
const RESULT_TABLES = OrderedDict("summary" => "Summary", "species" => "Species", "phases" => "Phases")
const ROWS_PER_PAGE = (10, 25, 50, 100)
const SIZE_LIMITS_MM = (10, 1000)
const DPI_LIMITS = (50, 2400)
"""Width of the preview in the "Save plot" dialog [px]."""
const PREVIEW_PX = 440
"""A running run is read again at most every this many seconds (longer when reading it is slow)."""
const FOLLOW_PERIOD = 2.0

# ---------------------------------------------------------------- runs (Python: State.sources, run, tables)
"""
Runs to show, {source => label}: this session's runs (newest first), then the
saved results folders. A source is "live:<run id>" or "saved:<folder>".
"""
function sources(state::State)
    out = OrderedDict{String,String}()
    session = Set{String}()
    if state.pool !== nothing
        lock(state.pool.lock) do
            for r in reverse(state.pool.runs)
                out["live:$(r.id)"] = "#$(r.id) $(r.name) ($(r.status), $(r.done_points)/$(r.total))"
                r.output_dir === nothing || push!(session, resolve_path(r.output_dir))
            end
        end
    end
    for folder in saved_runs(state.results_dir)
        resolve_path(folder) in session || (out["saved:$folder"] = relpath(folder, state.results_dir))
    end
    return out
end

"""The run of this session behind a source, or `nothing`."""
function live_run(state::State, source)
    (source === nothing || state.pool === nothing || !startswith(source, "live:")) && return nothing
    i = findfirst(r -> "live:$(r.id)" == source, state.pool.runs)
    return i === nothing ? nothing : state.pool.runs[i]
end

function run_tables(state::State, source)
    r = live_run(state, source)
    r === nothing || return live_tables(r)
    source !== nothing && startswith(source, "saved:") && return load_saved(source[length("saved:")+1:end], state.results_dir)
    return nothing
end

"""
(s, a) of a run's feed (`feed_fractions`), or `nothing` without a total mass:
then the basis "total feed" is not offered. Molar masses of feed species come
from the run's own tables, else from the model.
"""
function run_fractions(tables::RunTables, model=nothing)
    tables.case === nothing && return nothing
    masses = Q.molar_masses(tables.species)
    from_model = model === nothing ? nothing : molar_mass_function(registry_elements(model.registry))
    mass(name) = name == Q.WATER ? water_molar_mass() : haskey(masses, name) ? masses[name] :
                 from_model === nothing ? throw(KeyError(name)) : from_model(name)
    s, a = try
        feed_fractions(tables.case.feed, mass)
    catch exc
        exc isa InterruptException && rethrow()
        return nothing
    end
    return s === nothing ? nothing : (Float64(s), Float64(a))
end

"""Measured data saved with a run, or `nothing`."""
function run_measured(tables::RunTables)
    c = tables.case === nothing ? nothing : tables.case.comparison
    (tables.comparison === nothing || !(c isa AbstractDict) || isempty(c)) && return nothing
    label = get(c, "label", "")
    return PB.Measured(; table=tables.comparison, quantity=get(c, "quantity", "mol_per_kg_dry_feed"),
                       label=label === nothing || isempty(label) ? "Measured" : label)
end

# ---------------------------------------------------------------- the tab
"""(T [°C], P [bar])"""
const Point = Tuple{Float64,Float64}

@kwdef mutable struct ResultsTab
    state::State
    sources::OrderedDict{String,String} = OrderedDict{String,String}()
    source::Union{Nothing,String} = nothing
    tables::Union{Nothing,RunTables} = nothing
    fractions::Union{Nothing,Tuple{Float64,Float64}} = nothing
    colours::OrderedDict{String,Int} = OrderedDict{String,Int}()
    done::Int = 0                  # solved points of a live run when it was read
    read_at::Float64 = 0.0         # when, and how long it took
    read_seconds::Float64 = 0.0
    # the settings panel
    kind::String = "phases"
    map_item::String = PB.CGE_ITEM
    amount::String = "mol"
    basis::String = "dry"
    composition::String = "mol"
    exclude_water::Bool = false
    x_axis::String = "T"
    fixed::Dict{String,Float64} = Dict{String,Float64}()      # chosen value per column (°C, bar)
    t_unit::String = state.settings["temperature_unit"]
    p_unit::String = state.settings["pressure_unit"]
    units_changed::Bool = false
    selected::Union{Nothing,Vector{String}} = nothing         # species ticked by the user; nothing = the largest 8
    include_water::Bool = false
    log::Bool = false
    theme::String = haskey(PS.PALETTES, state.settings["color_theme"]) ? state.settings["color_theme"] : PS.DEFAULT_THEME
    line_width::Float64 = state.settings["line_width"] in PS.LINE_WIDTHS ? state.settings["line_width"] : PS.DEFAULT_LINE_WIDTH
    spec::Union{Nothing,PS.PlotSpec} = nothing
    message::String = CHOOSE_RUN
    # points with more than one result (multiple_results.jl)
    results::OrderedDict{Point,Vector{String}} = OrderedDict{Point,Vector{String}}()   # the results at each of them
    comparing::Bool = false                                  # the plots draw them together
    hidden::Set{Tuple{Point,String}} = Set{Tuple{Point,String}}()   # except these
    compared::Any = nothing                                  # the tables of each result drawn (see `comparison!`)
    choosing::Bool = false                                   # the dialog is open
    point::Int = 1                                           # its point
    draft::Union{Nothing,Dict{Point,String}} = nothing       # its choices, not applied yet
    # the tables card
    table::String = "summary"
    page::Int = 1
    rows_per_page::Int = 10
    sort_by::Union{Nothing,String} = nothing
    descending::Bool = false
    # the "Save plot" dialog; its typed fields are `texts`, sent only when the server changes them
    saving::Bool = false
    layout::String = "one"
    panel::Int = 1
    format::String = "PNG"
    shared_legend::Bool = true
    texts::Dict{String,String} = Dict("width" => "", "height" => "", "dpi" => "")
    texts_changed::Bool = false
    save_problem::String = ""
    notifications::Vector{Tuple{String,String}} = Tuple{String,String}[]
end
ResultsTab(state::State) = ResultsTab(; state)

notify!(tab::ResultsTab, text, type="info") = push!(tab.notifications, (String(text), type))

# ---------------------------------------------------------------- runs
"""New list of runs; a run whose folder is gone is no longer shown."""
function refresh_sources!(tab::ResultsTab)
    tab.sources = sources(tab.state)
    tab.source === nothing || haskey(tab.sources, tab.source) || select_source!(tab, nothing)
    return tab
end

"""Show a run (`nothing`: none). Another run starts with its largest species and the first table page."""
function select_source!(tab::ResultsTab, source)
    tab.source == source || (tab.selected = nothing; tab.page = 1; empty!(tab.fixed))
    other = tab.source != source
    tab.source = source
    read_run!(tab; other)
end

"""Read the tables of the chosen run and make the settings fit them."""
function read_run!(tab::ResultsTab; other=false)
    r = live_run(tab.state, tab.source)
    tab.done = r === nothing ? 0 : r.done_points
    t = time()
    tab.tables = try
        run_tables(tab.state, tab.source)
    catch exc
        exc isa InterruptException && rethrow()
        notify!(tab, "Could not read the results: $(one_line(exc))", "negative")
        nothing
    end
    tab.read_at, tab.read_seconds = time(), time() - t
    tables = tab.tables
    tab.fractions = tables === nothing ? nothing : run_fractions(tables, tab.state.model)
    # from the tables as saved: choosing another result at a point does not change the colours
    tab.colours = tables === nothing ? OrderedDict{String,Int}() : PB.run_colours(tables.base[2])
    read_results!(tab; other)
    if !tab.units_changed   # the units of the Case tab, until changed here
        tab.t_unit, tab.p_unit = tab.state.settings["temperature_unit"], tab.state.settings["pressure_unit"]
    end
    if tables !== nothing
        if other && tables.case === nothing && tables.path !== nothing && isfile(joinpath(tables.path, "case.toml"))
            notify!(tab, "The run's case.toml could not be read. The plots have no amounts per total feed, cut-off or measured data.", "warning")
        end
        tab.fractions === nothing && tab.basis == "total" && (tab.basis = "dry")
        tab.kind == "map" && !PB.map_available(tables.summary) && (tab.kind = "phases")
        # one temperature and several pressures: plot against pressure
        other && length(Q.grid_values(tables.summary, "T_C")) == 1 && length(Q.grid_values(tables.summary, "P_bar")) > 1 && (tab.x_axis = "P")
    end
    return tab
end

"""
Every second or two while the tab is open: new runs in the list, and new points
of the run shown. Without a chosen run the newest one is shown.
"""
function follow!(tab::ResultsTab; now=time())
    refresh_sources!(tab)
    tab.source === nothing && !isempty(tab.sources) && return select_source!(tab, first(keys(tab.sources)))
    r = live_run(tab.state, tab.source)
    # reading a large run takes a while: at most a fifth of the time goes into it
    if r !== nothing && r.done_points != tab.done && now - tab.read_at >= max(FOLLOW_PERIOD, 5 * tab.read_seconds)
        read_run!(tab)
    end
    return tab
end

# ---------------------------------------------------------------- choices
"""Choices that are one of some keys: field => keys."""
const RESULT_CHOICES = Dict(:kind => keys(PB.PLOTS), :amount => keys(Q.AMOUNTS), :basis => keys(Q.BASIS_OPTIONS),
                            :composition => keys(COMPOSITIONS), :x_axis => keys(X_AXES), :table => keys(RESULT_TABLES))
const RESULT_SWITCHES = (:exclude_water, :include_water, :log)

"""Set a choice of the settings panel; a value that is not offered is ignored."""
function choose!(tab::ResultsTab, field::Symbol, value)
    if haskey(RESULT_CHOICES, field)
        value in RESULT_CHOICES[field] || return tab
        field === :kind && haskey(disabled_plots(tab), value) && return tab
        field === :basis && haskey(disabled_bases(tab), value) && return tab
        setfield!(tab, field, String(value))
        field === :table && (tab.page = 1; tab.sort_by = nothing)
    elseif field in RESULT_SWITCHES
        setfield!(tab, field, value === true)
    elseif field === :map_item
        value isa AbstractString && (tab.map_item = value)
    elseif field === :fixed
        value isa Real && (tab.fixed[PB.fixed_column(options(tab))] = value)
    elseif field === :unit
        if value in Units.TEMPERATURE_UNITS
            tab.t_unit, tab.units_changed = value, true
        elseif value in Units.PRESSURE_UNITS
            tab.p_unit, tab.units_changed = value, true
        end
    elseif field === :theme && haskey(PS.PALETTES, value)
        tab.theme = tab.state.settings["color_theme"] = value
    elseif field === :line_width && value in PS.LINE_WIDTHS
        tab.line_width = value
        tab.state.settings["line_width"] = isinteger(value) ? Int(value) : Float64(value)
    end
    return tab
end

disabled_plots(tab) = tab.tables === nothing || PB.map_available(tab.tables.summary) ? Dict{String,String}() : Dict("map" => MAP_NEEDS_GRID)
disabled_bases(tab) = tab.tables === nothing || tab.fractions !== nothing ? Dict{String,String}() : Dict("total" => Q.NO_TOTAL_MASS)

"""PlotOptions of the settings panel."""
function options(tab::ResultsTab; species=tab.selected)
    s, a = something(tab.fractions, (nothing, 0.0))
    tables = tab.tables
    column = tab.x_axis == "T" ? "P_bar" : "T_C"
    values = tables === nothing ? Float64[] : Q.grid_values(tables.summary, column)
    chosen = get(tab.fixed, column, NaN)
    i = findfirst(v -> Q.same(v, chosen), values)
    return PB.PlotOptions(; x_axis=tab.x_axis, fixed=i === nothing ? nothing : values[i], amount=tab.amount, basis=tab.basis, s, a,
                          species, include_water=tab.include_water, log=tab.log, composition=tab.composition,
                          exclude_water=tab.exclude_water, map_item=map_item(tab),
                          cutoff_C=tables === nothing || tables.case === nothing ? nothing : tables.case.aqueous_cutoff_C,
                          measured=tables === nothing ? nothing : run_measured(tables), colours=tab.colours, t_unit=tab.t_unit, p_unit=tab.p_unit)
end

"""The chosen map item, or the first one when this run does not have it."""
map_item(tab) = tab.tables === nothing || haskey(PB.map_items(tab.tables), tab.map_item) ? tab.map_item : PB.CGE_ITEM

"""Species drawn now (without water): the ticked ones, else the largest (in any of the results drawn)."""
function shown_species(tab::ResultsTab, o=options(tab))
    tab.selected === nothing || return tab.selected
    tab.tables === nothing && return String[]
    tables, others = drawn_tables(tab)
    return PB.largest_species(tab.kind, tables, o; others=values(others))
end

"""Tick or untick a species in the list."""
function tick!(tab::ResultsTab, name, on)
    others = filter(!=(name), shown_species(tab))
    tab.selected = on === true ? [others; String(name)] : others
    return tab
end

# ---------------------------------------------------------------- drawing
"""Build the plot of the current choices (`tab.spec`; `nothing` with `tab.message` when there is none)."""
function draw!(tab::ResultsTab)
    tab.spec, tab.message = nothing, isempty(tab.sources) ? NO_RUNS : CHOOSE_RUN
    tab.tables === nothing && return tab
    try
        tables, others = drawn_tables(tab)
        tab.spec = isempty(others) ? PB.build_plot(tab.kind, tables, options(tab)) :
                   PB.compare_plot(tab.kind, tables, others, compared_points(tab), options(tab; species=shown_species(tab)); dashes=compared_dashes(tab))
        tab.message = tab.spec.message
    catch exc
        exc isa InterruptException && rethrow()
        @error "The plot could not be drawn" exception = (exc, catch_backtrace())
        tab.message = "Cannot draw this plot: $(one_line(exc))"
    end
    return tab
end

"""The Plotly figure of `tab.spec`. A zoom is kept while the axes stay the same."""
function figure(tab::ResultsTab)
    (tab.spec === nothing || !isempty(tab.spec.message)) && return empty_figure()
    axes = (tab.source, tab.kind, tab.x_axis, tab.amount, tab.basis, tab.composition, tab.t_unit, tab.p_unit, tab.log)
    return plotly_figure(tab.spec, tab.theme, tab.line_width; view=join(something.(axes, ""), "|"))
end

_choices(dict, disabled=Dict{String,String}()) = [_d(; value=k, label=v, disable=haskey(disabled, k)) for (k, v) in dict]

"""Everything the settings panel and the plot's header show."""
function results_view(tab::ResultsTab)
    o, tables = options(tab), tab.tables
    x_is_T = tab.x_axis == "T"
    unit_choices(units) = [_d(; value=u, label=Units.label(u)) for u in units]
    t_units, p_units = unit_choices(Units.TEMPERATURE_UNITS), unit_choices(Units.PRESSURE_UNITS)
    column = PB.fixed_column(o)
    items = tables === nothing ? OrderedDict{String,String}() : PB.map_items(tables, o.amount, o.basis)
    species_plot = tab.kind in PB.SPECIES_PLOTS
    shown = species_plot ? Set(shown_species(tab, o)) : Set{String}()
    names = tables === nothing || !species_plot ? String[] : filter(!=(Q.WATER), drawn_species(tab))
    style(name) = PS.resolve_style(PS.Series(; x=[], y=[], name, colour=get(tab.colours, name, 0)), tab.theme)
    return Dict{String,Any}(
        "ready" => true, "sources" => [_d(; value=k, label=v) for (k, v) in tab.sources], "source" => tab.source, "has_run" => tables !== nothing,
        "status" => tables === nothing ? "" : "$(Q.n_solved(tables.summary)) of $(plural(isempty(tables.summary) ? 0 : nrows(tables.summary), "point")) solved",
        "banner" => banner(tab), "comparing" => tab.comparing,
        "kind" => tab.kind, "kinds" => _choices(PB.PLOTS, disabled_plots(tab)), "kind_reason" => join(values(disabled_plots(tab)), " "),
        "map_item" => o.map_item, "map_items" => _choices(items),
        "amount" => tab.amount, "basis" => tab.basis, "bases" => _choices(Q.BASIS_OPTIONS, disabled_bases(tab)),
        "basis_reason" => join(values(disabled_bases(tab)), " "),
        "amounts_used" => tab.kind in PB.AMOUNT_PLOTS || (tab.kind == "map" && startswith(o.map_item, "species:")),
        "composition" => tab.composition, "exclude_water" => tab.exclude_water,
        "x_axis" => tab.x_axis, "x_unit" => x_is_T ? tab.t_unit : tab.p_unit, "x_units" => x_is_T ? t_units : p_units,
        "fixed_label" => x_is_T ? "At pressure" : "At temperature", "fixed" => tables === nothing ? nothing : PB.fixed_value(tables, o),
        "fixed_values" => tables === nothing ? Any[] : [_d(; value=v, label=PB.value_text(o, column, v)) for v in Q.grid_values(tables.summary, column)],
        "fixed_unit" => x_is_T ? tab.p_unit : tab.t_unit, "fixed_units" => x_is_T ? p_units : t_units,
        "species_plot" => species_plot, "include_water" => tab.include_water, "log" => tab.log,
        "species" => [(c = style(n); _d(; name=n, on=n in shown, colour=c[1], dash=c[2])) for n in names],
        "theme" => tab.theme, "palette" => PS.palette(tab.theme), "line_width" => tab.line_width,
        "message" => tab.message, "can_save" => tab.spec !== nothing && isempty(tab.spec.message),
        "tall" => tab.spec !== nothing && tab.spec.rows > 1)
end

# ---------------------------------------------------------------- tables
result_table(tab::ResultsTab) =
    tab.tables === nothing ? DataTable() : tab.table == "summary" ? tab.tables.summary : tab.table == "species" ? tab.tables.species : tab.tables.phases

"""A table cell: numbers to 6 significant figures, empty for a missing value."""
_cell(v) = v === missing || v === nothing || (v isa AbstractFloat && !isfinite(v)) ? nothing : v isa AbstractFloat ? round(v; sigdigits=6) : v

"""Row order: by the sort column, missing values last."""
function _row_order(t::DataTable, by, descending)
    (by === nothing || !haskey(t, by)) && return collect(1:nrows(t))
    column = t[by]
    blank(v) = v === missing || v === nothing || (v isa AbstractFloat && isnan(v))
    filled = [i for i in 1:nrows(t) if !blank(column[i])]
    numbers = all(i -> column[i] isa Real, filled)
    sort!(filled; by=i -> numbers ? Float64(column[i]) : string(column[i]), rev=descending, alg=MergeSort)
    return [filled; [i for i in 1:nrows(t) if blank(column[i])]]
end

"""
One page of the open table. The rows are sorted and cut here, not in the page: a
run of thousands of points has hundreds of thousands of species rows.
"""
function table_view(tab::ResultsTab)
    t = result_table(tab)
    n = isempty(t) ? 0 : nrows(t)
    tab.page = clamp(tab.page, 1, max(1, cld(n, tab.rows_per_page)))
    from = (tab.page - 1) * tab.rows_per_page
    here = n == 0 ? Int[] : _row_order(t, tab.sort_by, tab.descending)[from+1:min(from + tab.rows_per_page, n)]
    return Dict{String,Any}(
        "table" => tab.table, "columns" => n == 0 ? Any[] : [_d(; name=c, label=c, field=c, sortable=true, align="left") for c in t.columns],
        "rows" => [merge!(_d(; _row=i), Dict{String,Any}(c => _cell(t[c][i]) for c in t.columns)) for i in here],
        "pagination" => _d(; page=tab.page, rowsPerPage=tab.rows_per_page, rowsNumber=n, sortBy=tab.sort_by, descending=tab.descending))
end

"""The page, length or order of the table was changed (Quasar's pagination object)."""
function turn_page!(tab::ResultsTab, p)
    tab.page = max(1, Int(get(p, "page", 1)))
    tab.rows_per_page = get(p, "rowsPerPage", 10) in ROWS_PER_PAGE ? Int(p["rowsPerPage"]) : ROWS_PER_PAGE[end]
    tab.sort_by = get(p, "sortBy", nothing)
    tab.descending = get(p, "descending", false) === true
    return tab
end

"""File name without extension: the case's name."""
stem(tab::ResultsTab) = tab.tables === nothing || tab.tables.case === nothing || isempty(tab.tables.case.name) ? "results" : tab.tables.case.name

"""summary.csv, species.csv and phases.csv in one ZIP file (bytes)."""
function tables_zip(tables::RunTables)
    io = IOBuffer()
    ZipArchives.ZipWriter(io) do zip
        for (name, t) in ("summary" => tables.summary, "species" => tables.species, "phases" => tables.phases)
            ZipArchives.zip_newfile(zip, "$name.csv"; compress=true)
            write(zip, csv_text(t))
        end
    end
    return take!(io)
end

# ---------------------------------------------------------------- the "Save plot" dialog
"""
The package that draws plot files (CairoMakie). It is loaded at the first use,
not with the app: it takes a few seconds and memory that most sessions don't need.
"""
plot_files() = Base.require(@__MODULE__, :HTGPlotFiles)

"""Open the dialog with the layout seen on the tab."""
function open_save!(tab::ResultsTab)
    (tab.spec === nothing || !isempty(tab.spec.message)) && return tab
    tab.saving = true
    tab.panel = something(findfirst(!isempty, tab.spec.panels), 1)
    return choose_layout!(tab, length(PS.layout_options(tab.spec)) > 1 && tab.spec.rows > 1 ? "grid" : "one")
end

"""Choose a layout: its size, format and legend as last saved."""
function choose_layout!(tab::ResultsTab, layout)
    haskey(PS.layout_options(tab.spec), layout) || return tab
    tab.layout = layout
    values = export_defaults(tab.state.settings, layout)
    number(v) = Units.format_number(v)
    merge!(tab.texts, Dict("width" => number(values["width_mm"]), "height" => number(values["height_mm"]), "dpi" => number(values["dpi"])))
    tab.texts_changed = true
    tab.format, tab.shared_legend = uppercase(values["format"]), values["shared_legend"]
    return tab
end

"""The dialog's choices as keyword arguments of the renderer, or a text saying which field is wrong."""
function save_choices(tab::ResultsTab)
    number(key) = something(tryparse(Float64, replace(strip(tab.texts[key]), ',' => '.')), NaN)
    width, height, dpi = number("width"), number("height"), number("dpi")
    for (name, v) in ("Width" => width, "Height" => height)
        SIZE_LIMITS_MM[1] <= v <= SIZE_LIMITS_MM[2] || return "$name: enter a value from $(SIZE_LIMITS_MM[1]) to $(SIZE_LIMITS_MM[2]) mm."
    end
    if tab.format == "PNG"
        DPI_LIMITS[1] <= dpi <= DPI_LIMITS[2] || return "Resolution: enter a value from $(DPI_LIMITS[1]) to $(DPI_LIMITS[2]) dpi."
    else
        dpi = isnan(dpi) ? PS.DEFAULT_DPI : dpi   # not used
    end
    return (; layout=tab.layout, width_mm=width, height_mm=height, dpi=round(Int, dpi), format=tab.format,
            shared_legend=tab.shared_legend, panel=tab.panel)
end

"""The plot file as bytes."""
render_file(tab::ResultsTab; choices...) =
    Base.invokelatest(plot_files().render_bytes, tab.spec; theme=tab.theme, line_width=tab.line_width, choices...)

"""The preview as a data URL; "" (with `tab.save_problem`) when there is none."""
function preview!(tab::ResultsTab)
    choices = save_choices(tab)
    tab.save_problem = choices isa String ? choices : ""
    choices isa String && return ""
    dpi = clamp(round(Int, PREVIEW_PX * 25.4 / choices.width_mm), 20, 200)
    try
        return "data:image/png;base64," * base64encode(render_file(tab; choices..., format="PNG", dpi))
    catch exc   # the preview must never break the dialog
        exc isa InterruptException && rethrow()
        @error "The preview could not be drawn" exception = (exc, catch_backtrace())
        tab.save_problem = "No preview: $(one_line(exc))"
        return ""
    end
end

"""The file to save: (bytes, file name), remembering the choices for the layout; `nothing` when it cannot be drawn."""
function plot_file!(tab::ResultsTab)
    choices = save_choices(tab)
    choices isa String && return nothing
    format = lowercase(choices.format)
    whole(v) = isinteger(v) ? Int(v) : v
    set_export_defaults(tab.state.settings, choices.layout; width_mm=whole(choices.width_mm), height_mm=whole(choices.height_mm),
                        dpi=choices.dpi, format, shared_legend=choices.shared_legend)
    try
        return render_file(tab; choices...), "$(stem(tab))_$(tab.kind).$format"
    catch exc
        exc isa InterruptException && rethrow()
        @error "The plot file could not be drawn" exception = (exc, catch_backtrace())
        notify!(tab, "Could not draw the plot: $(one_line(exc))", "negative")
        return nothing
    end
end

"""What the dialog shows."""
function save_view(tab::ResultsTab)
    (tab.saving && tab.spec !== nothing) || return Dict{String,Any}("open" => false)
    layouts, choices = PS.layout_options(tab.spec), save_choices(tab)
    return Dict{String,Any}(
        "open" => true, "layout" => tab.layout, "layouts" => [_d(; value=k, label=PS.LAYOUTS[k]) for k in keys(layouts)],
        "caption" => get(layouts, tab.layout, ""), "panel" => tab.panel,
        "panels" => tab.layout == "one" && length(tab.spec.panels) > 1 ?
                    [_d(; value=i, label=p.title) for (i, p) in enumerate(tab.spec.panels) if !isempty(p)] : Any[],
        "format" => tab.format, "shared_legend" => tab.shared_legend, "problem" => choices isa String ? choices : tab.save_problem,
        "ok" => !(choices isa String),
        "summary" => choices isa String ? "" : PS.summary_line(tab.spec, choices.layout, choices.width_mm, choices.height_mm, choices.format, choices.panel))
end
