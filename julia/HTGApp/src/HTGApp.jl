"""
HTGApp: the app of HTG equilibrium in Julia (Phase 2, milestone M4): a
Genie/Stipple page in an Electron window, on the science core HTGEquilibrium.
A separate package so that the core, its command line and its tests do not
load the GUI packages. Python counterpart: `src/htg/gui/`.

    julia/htg gui                                   # the launcher (Linux, macOS)
    julia --project=julia/HTGApp -t auto -m HTGApp gui [--browser] ...
"""
module HTGApp

using HTGEquilibrium
using HTGEquilibrium: Settings, load_settings, OrderedDict, load_model_from_args, worker_threads, all_molecular,
                      resolve_user_dir, feed_mode, water_molar_mass, DataTable   # StippleUI has a DataTable too
using Artifacts
using Base64: base64encode
import Random
import ZipArchives
using Dates
using PrecompileTools: @compile_workload
using Printf
using Logging
using Sockets
using JSON
using Stipple, Stipple.ReactiveTools
using StippleUI
using StipplePlotly: StipplePlotly   # its Plotly component and plotly.js, served by the app
using Genie
using Electron

export State, worker_summary, status_text, output_folder, run_app, use_model!, ready
export CaseDocument, CaseEditor, open_document, new_document

include("case_form.jl")  # the Case tab's wording, field parsing, notices, derived numbers
include("document.jl")   # CaseDocument: the case being edited
include("state.jl")      # State, worker_summary, output_folder, load!
include("editor.jl")     # CaseEditor: the Case tab's form without the page
include("plotly.jl")     # PlotSpec -> Plotly figure
include("results_tab.jl")   # ResultsTab: the Results tab without the page
include("multiple_results.jl")   # points with more than one result: their dialog, comparing them
include("page.jl")       # the page: header, status line, tabs; offline icon font
include("case_tab.jl")   # the Case tab on the page (one CaseEditor per page)
include("results_page.jl")  # the Results tab on the page, saving files
include("queue_tab.jl")  # the Queue tab: worker pool and run progress
include("page_js.jl")    # the JavaScript of all tabs
include("window.jl")     # can Electron open a window? (else the browser)
include("shell.jl")      # server, window, native dialogs, life cycle (run_app)
include("selftest.jl")   # HTG_SELFTEST=1: checks in the window
include("cli.jl")        # htg gui: main (@main)

# Compile the Case, Queue and Results tabs' code into the package image. Otherwise the first page
# compiles it while the solver's warm-up compiles (about a minute), and the
# Case tab stays empty until both are done.
# PrecompileTools also keeps the code of other packages that this compiles.
@compile_workload begin
    let dir = mktempdir()
        state = State(; results_dir=dir, cases_dir=dir, settings=HTGEquilibrium.Settings(joinpath(dir, "settings.toml")))
        ed = CaseEditor(state; async_bands=false, band_check=(T, P; margin_C=0.5) -> Any[])
        for (key, text) in (("feed.total", "10"), ("feed.solids", "15"), ("feed.element:C", "30.4"),
                            ("conditions.temperatures", "300:400 n=3"), ("aqueous.cutoff", "x"))
            edit!(ed, key, text)
        end
        share_unit!(ed, "ash", "kg")
        switch_conditions!(ed, "points")
        switch_feed!(ed, "species")
        JSON.json(form_view(ed))
        write!(ed, joinpath(dir, "case.toml"))
        case_tab_html()
        queue_tab_html()
        # a pool with a worker and two runs, never started
        use_model!(state, load_model(; user_data=nothing))
        pool = state.pool = WorkerPool(1; model=state.model, warm_up=false)
        pool.started = true
        pool.workers[0] = HTGEquilibrium.PoolWorker(0, "busy", nothing, false, "", false, nothing)
        runs = [submit(state, load_case(HTGEquilibrium.CASE_TEMPLATE)) for _ in 1:2]
        runs[1].started = time()
        push!(runs[1].log, "line")
        status_text(state)
        apply_workers!(state, "1")
        cancel_run!(state, runs[2].id)
        JSON.json(queue_view(state, [runs[1].id]))
        # a small saved run, every plot, tables, and the dialog without its preview (CairoMakie is loaded later)
        results_tab_html()
        folder = stand_in_run(joinpath(dir, "made"))
        tab = ResultsTab(state)
        follow!(tab)
        select_source!(tab, "saved:$folder")
        for kind in keys(PB.PLOTS)
            choose!(tab, :kind, kind)
            draw!(tab)
            JSON.json((figure(tab), results_view(tab), table_view(tab)))
        end
        choose!(tab, :kind, "phases")
        # points with more than one result: the dialog, a choice, comparing
        JSON.json(results_dialog_view(open_results!(tab)))
        apply_results!(use_result!(tab, "B"))
        show_result!(open_results!(tab), "B", true)
        draw!(start_comparing!(tab))
        JSON.json((figure(tab), results_view(tab)))
        stop_comparing!(close_results!(tab))
        choose!(tab, :unit, "K")
        tick!(tab, "methane", true)
        turn_page!(tab, Dict{String,Any}("page" => 1, "rowsPerPage" => 10, "sortBy" => "T_C", "descending" => true))
        draw!(tab)
        open_save!(tab)
        JSON.json((table_view(tab), save_view(tab)))
        tables_zip(tab.tables)
        # The page and its script. Not through the page's route: Genie then includes a
        # temporary view file, and with that file gone Julia would compile this package
        # again at every start.
        register_page()
        string(Genie.Renderer.Html.ParsedHTMLString(ui()))
        Stipple.Elements.vue_integration(Stipple.@type(); core_theme=false)
        model = Stipple.init(Stipple.@type())
        # what the tabs send to a page, and some events from it
        STATE[] = state
        event(op, args...) = JSON.parse(JSON.json(Dict("op" => op, "args" => args)))
        push_options!(model)
        push_case!(model, ed)
        push_queue!(model)
        queue_event!(model, event("log", runs[1].id, true))
        tab.saving = false
        for e in (event("source", "saved:$folder"), event("set", "kind", "total"), event("set", "log", true), event("species", "methane", false),
                  event("largest"), event("table_page", Dict("page" => 1, "rowsPerPage" => 25)), event("multi_open"), event("multi_point", 2),
                  event("multi_use", "B"), event("multi_show", "B", true), event("multi_compare"), event("multi_stop"), Dict("op" => "follow"))
            results_event!(model, tab, e)
            push_results!(model, tab)
        end
        STATE[] = nothing
        for enqueue! in (results_enqueue!, case_enqueue!)
            precompile(enqueue!, (typeof(model), typeof(event("follow"))))
        end
        rm(dir; recursive=true, force=true)
    end
end

end # module
