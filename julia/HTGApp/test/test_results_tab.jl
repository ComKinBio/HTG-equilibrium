# The Results tab without the page (Python: tests/test_results_tab.py), on
# hand-made result tables. The page itself is checked by the self-test.
using HTGApp: ResultsTab, sources, refresh_sources!, select_source!, follow!, choose!, tick!, draw!, figure, results_view,
              run_fractions, table_view, turn_page!, tables_zip, stem, open_save!, choose_layout!, save_view, save_choices,
              preview!, plot_file!, results_tab_html, MAP_NEEDS_GRID, NO_RUNS, CHOOSE_RUN, ZipArchives
using HTGEquilibrium: Quantities, PlotSpecs, export_defaults
include(joinpath(@__DIR__, "..", "..", "HTGEquilibrium", "test", "plot_tables.jl"))
using .PlotTables: make_tables

const GRID_CASE = """
name = "grid"
format = 2
[conditions]
temperature_C = [300, 400, 450, 500]
pressure_bar = [240, 300]
[feed]
total_kg = 10.0
solids = { value = 15.0, unit = "%" }
ash = { value = 8.0, unit = "%" }
elements_wt_percent = { C = 50, H = 6, O = 44 }
"""

"""A saved run in `folder`: two pressures (240, 300 bar) x 300, 400, 450 (failed), 500 °C."""
function write_run(folder, case=GRID_CASE; tables=make_tables(; P=[240.0, 300.0]))
    mkpath(folder)
    for name in (:summary, :species, :phases)
        write(joinpath(folder, "$name.csv"), csv_text(getfield(tables, name)))
    end
    case === nothing || write(joinpath(folder, "case.toml"), case)
    return folder
end

png_pixels(data) = (Int(ntoh(reinterpret(UInt32, data[17:20])[1])), Int(ntoh(reinterpret(UInt32, data[21:24])[1])))
ids(list) = [o["value"] for o in list]
labels(list) = [o["label"] for o in list]

@testset "Results tab" begin
    work = realpath(mktempdir())
    results = joinpath(work, "results")
    grid, old = write_run(joinpath(results, "grid")), write_run(joinpath(results, "old"), nothing)
    config = mktempdir()
    state = State(; results_dir=results, cases_dir=work, settings=load_settings(config))
    """A tab that shows `folder`, drawn."""
    function shown(folder=grid)
        tab = ResultsTab(state)
        refresh_sources!(tab)
        draw!(select_source!(tab, "saved:$folder"))
    end
    set!(tab, field, value) = draw!(choose!(tab, field, value))
    lines(tab, panel=1) = Dict(s.name => s for s in tab.spec.panels[panel].series)

    model = load_model(; user_data=nothing)
    @testset "feed fractions" begin
        fractions(name, case, model=nothing) = run_fractions(load_saved(write_run(joinpath(work, "f", name), case)), model)
        @test all(isapprox.(fractions("a", GRID_CASE), (0.15, 0.08)))
        @test fractions("b", nothing) === nothing
        # the dry analysis is kept: the 50 % not covered by elements is ash
        conditions = "[conditions]\ntemperature_C = 400\npressure_bar = 240\n"
        legacy = "name = \"x\"\n$(conditions)[feed]\nelements_wt_percent = { C = 50 }\nwater_g_per_g_dry = 4.0\n"
        @test all(isapprox.(fractions("c", legacy), (0.2, 0.5)))
        species = "format = 2\n$(conditions)[feed.species]\nwater = { value = 4.5, unit = \"kg\" }\ncellulose = { value = 0.5, unit = \"kg\" }\n"
        @test fractions("d", species) === nothing   # no molar mass of cellulose in these tables: it comes from the model
        @test all(isapprox.(fractions("d", species, model), (0.1, 0.0)))
        @test fractions("e", replace(species, "cellulose = { value = 0.5, unit = \"kg\" }" => "glucose = { value = 2.0, unit = \"mol\" }")) === nothing
    end

    @testset "runs" begin
        tab = ResultsTab(state)
        refresh_sources!(tab)
        @test Set(keys(tab.sources)) == Set(["saved:$grid", "saved:$old"]) && Set(values(tab.sources)) == Set(["grid", "old"])
        @test draw!(tab).message == CHOOSE_RUN && !results_view(tab)["can_save"]
        follow!(tab)   # opening the tab shows the newest run
        @test tab.source == first(keys(tab.sources)) && tab.tables !== nothing
        gone = write_run(joinpath(results, "gone"))
        draw!(select_source!(refresh_sources!(tab), "saved:$gone"))
        @test tab.spec !== nothing
        rm(gone; recursive=true)
        refresh_sources!(tab)
        @test tab.source === nothing && draw!(tab).spec === nothing
        nothing_yet = ResultsTab(State(; results_dir=joinpath(work, "none"), cases_dir=work, settings=load_settings(mktempdir())))
        @test draw!(follow!(nothing_yet)).message == NO_RUNS
        # a damaged file gives a message, not an error
        broken = write_run(joinpath(results, "broken"))
        rm(joinpath(broken, "species.csv"))
        select_source!(refresh_sources!(tab), "saved:$broken")
        @test tab.tables === nothing && startswith(tab.notifications[1][1], "Could not read the results: ") && tab.notifications[1][2] == "negative"
        # a case file that cannot be read hides only what comes from it
        empty!(tab.notifications)
        write_run(broken, "name = ")
        @test_logs (:warn, r"Could not read .*case.toml") draw!(select_source!(select_source!(tab, nothing), "saved:$broken"))
        @test tab.spec !== nothing && tab.fractions === nothing && startswith(tab.notifications[1][1], "The run's case.toml could not be read.")
        rm(broken; recursive=true)
    end

    @testset "a run of this session" begin
        live = State(; results_dir=results, cases_dir=work, settings=load_settings(mktempdir()))
        use_model!(live, model)
        live.pool = idle_pool(model)
        r = submit(live, load_case(HTGEquilibrium.CASE_TEMPLATE))
        tab = draw!(follow!(ResultsTab(live)))
        @test tab.source == "live:$(r.id)" && tab.sources[tab.source] == "#$(r.id) $(r.name) (queued, 0/$(r.total))"
        @test tab.message == "No points solved yet." && !results_view(tab)["can_save"] && isempty(figure(tab)["data"])
        @test isempty(table_view(tab)["rows"]) && stem(tab) == r.name
        # read again only when points were added, and not at once
        before = tab.read_at
        follow!(tab; now=before + 60)
        @test tab.read_at == before
        tab.done = -1
        follow!(tab; now=before + 0.5)
        @test tab.read_at == before
        follow!(tab; now=before + 60)
        @test tab.read_at > before && tab.done == 0
        # its own folder is not listed a second time among the saved runs
        r.output_dir = grid
        @test !haskey(sources(live), "saved:$grid") && haskey(sources(live), "saved:$old")
    end

    @testset "units convert every value" begin
        state.settings["pressure_unit"] = "MPa"   # the tab starts from the Case tab's units
        tab = shown()
        v = results_view(tab)
        @test v["status"] == "6 of 8 points solved" && v["fixed_label"] == "At pressure"
        @test tab.spec.title == "Amount in each phase · mol / kg dry feed · 24 MPa" && labels(v["fixed_values"]) == ["24 MPa", "30 MPa"]
        xtitle() = figure(tab)["layout"]["xaxis"]["title"]["text"]
        @test xtitle() == "Temperature [°C]" && tab.spec.panels[1].series[1].x == [300, 400, 450, 500]
        set!(tab, :unit, "K")
        @test xtitle() == "Temperature [K]" && tab.spec.panels[1].series[1].x ≈ [573.15, 673.15, 723.15, 773.15]
        @test figure(tab)["data"][1]["x"][1] ≈ 573.15
        set!(tab, :unit, "Pa")
        @test labels(results_view(tab)["fixed_values"]) == ["2.4e7 Pa", "3e7 Pa"] && endswith(tab.spec.title, " · 2.4e7 Pa")
        set!(tab, :fixed, 300.0)
        @test endswith(tab.spec.title, " · 3e7 Pa")
        set!(tab, :x_axis, "P")
        v = results_view(tab)
        @test v["fixed_label"] == "At temperature" && labels(v["fixed_values"]) == ["573.15 K", "673.15 K", "723.15 K", "773.15 K"]
        @test v["x_unit"] == "Pa" && v["fixed_unit"] == "K" && xtitle() == "Pressure [Pa]" && endswith(tab.spec.title, " · 573.15 K")
        @test tab.spec.panels[1].series[1].x ≈ [2.4e7, 3e7]
        set!(tab, :kind, "map")
        heat = tab.spec.panels[1].heatmap
        @test heat.x == ["573.15", "673.15", "723.15", "773.15"] && heat.y == ["2.4e7", "3e7"] && figure(tab)["data"][1]["x"] == heat.x
        @test state.settings["temperature_unit"] == "C"   # the units of the Results tab are no preferences
        state.settings["pressure_unit"] = "bar"
    end

    @testset "bases and species" begin
        tab = shown()
        @test !any(o["disable"] for o in results_view(tab)["bases"])
        set!(tab, :basis, "total")
        @test startswith(tab.spec.title, "Amount in each phase · mol / kg total feed") && lines(tab)["carbon dioxide"].y[1] ≈ 10 * 0.15
        @test isempty.(tab.spec.panels) == [false, false, false, true]
        listed(tab) = Dict(s["name"] => s["on"] for s in results_view(tab)["species"])
        @test listed(tab)["carbon dioxide"] && !haskey(listed(tab), "water") && !results_view(tab)["include_water"]
        draw!(tick!(tab, "methane", false))
        @test !haskey(lines(tab), "methane") && !listed(tab)["methane"]
        set!(tab, :include_water, true)
        @test haskey(lines(tab), "water")
        draw!(tick!(tab, "methane", true))
        @test haskey(lines(tab), "methane")
        tab.selected = nothing
        # a run without a total mass: the basis falls back and is disabled, with the reason
        draw!(select_source!(tab, "saved:$old"))
        v = results_view(tab)
        @test tab.basis == "dry" && v["bases"][1]["disable"] && v["basis_reason"] == Quantities.NO_TOTAL_MASS
        @test choose!(tab, :basis, "total").basis == "dry" && choose!(tab, :basis, "nonsense").basis == "dry"
        set!(tab, :kind, "gas")
        @test !results_view(tab)["amounts_used"] && startswith(tab.spec.title, "Gas composition")
    end

    @testset "colours and line are preferences" begin
        tab = shown()
        set!(tab, :theme, "Set2")
        set!(tab, :line_width, 3)
        trace = first(t for t in figure(tab)["data"] if t["name"] == "carbon dioxide")
        @test trace["line"]["color"] in PlotSpecs.PALETTES["Set2"] && trace["line"]["width"] == 3
        @test results_view(tab)["palette"] == PlotSpecs.PALETTES["Set2"]
        saved = load_settings(config)
        @test saved["color_theme"] == "Set2" && saved["line_width"] == 3 && ResultsTab(state).theme == "Set2"
        set!(tab, :theme, "Default")
        set!(tab, :line_width, 2)
    end

    @testset "the figure" begin
        tab = shown()
        fig = figure(tab)
        l = fig["layout"]
        @test l["xaxis"]["domain"] ≈ [0, 0.455] && l["yaxis"]["domain"] ≈ [0.57, 1] && l["yaxis4"]["domain"] ≈ [0, 0.43]
        @test l["xaxis4"]["visible"] == false && any(a["text"] == "No organic liquid at any point" for a in l["annotations"])
        @test l["xaxis"]["range"] ≈ [294, 506]   # the whole grid, with a margin
        gas = [t for t in fig["data"] if t["name"] == "carbon dioxide"]
        @test [t["showlegend"] for t in gas] == [true; fill(false, length(gas) - 1)]   # one legend entry for all panels
        @test gas[1]["y"][3] === nothing && occursin("null", JSON.json(fig))   # the failed point is a gap
        @test any(occursin("390", get(a, "text", "")) for a in l["annotations"]) == (tab.tables.case.aqueous_cutoff_C == 390)
        set!(tab, :log, true)
        @test figure(tab)["layout"]["yaxis"]["type"] == "log" && figure(tab)["layout"]["uirevision"] != l["uirevision"]
    end

    @testset "the map needs a grid" begin
        line = write_run(joinpath(results, "line"); tables=make_tables())
        tab = shown(line)
        v = results_view(tab)
        @test v["kinds"][end]["disable"] && v["kind_reason"] == MAP_NEEDS_GRID && choose!(tab, :kind, "map").kind == "phases"
        # the plot type falls back when the next run has no grid
        tab = set!(shown(), :kind, "map")
        @test tab.kind == "map" && draw!(select_source!(refresh_sources!(tab), "saved:$line")).kind == "phases"
        # one temperature and several pressures: against pressure
        column = write_run(joinpath(results, "column"); tables=make_tables(Dict(400 => PlotTables.AMOUNTS[400]); P=[200.0, 240.0], failed=()))
        @test shown(column).x_axis == "P"
        rm(line; recursive=true)
        rm(column; recursive=true)
    end

    @testset "tables and download" begin
        tab = shown()
        v = table_view(tab)
        @test length(v["rows"]) == 8 && v["pagination"]["rowsNumber"] == 8 && v["columns"][1]["name"] == "T_C"
        @test v["rows"][3]["gas_carbon_percent"] === nothing && v["rows"][3]["status"] == "failed"
        choose!(tab, :table, "species")
        v = table_view(tab)
        n = v["pagination"]["rowsNumber"]
        @test length(v["rows"]) == 10 && n == 2 * sum(length, values(PlotTables.AMOUNTS))
        turn_page!(tab, Dict("page" => 99, "rowsPerPage" => 25, "sortBy" => "mol_per_kg_dry_feed", "descending" => true))
        v = table_view(tab)
        @test v["pagination"]["page"] == cld(n, 25) && length(v["rows"]) == n - 25 * (cld(n, 25) - 1)
        tab.page = 1
        amounts = [r["mol_per_kg_dry_feed"] for r in table_view(tab)["rows"]]
        @test amounts[1] == 450 && issorted(amounts; rev=true)
        turn_page!(tab, Dict("page" => 1, "rowsPerPage" => 10, "sortBy" => "species", "descending" => false))
        @test table_view(tab)["rows"][1]["species"] == "carbon"
        # missing values are last in both directions
        choose!(tab, :table, "summary")
        for descending in (true, false)
            turn_page!(tab, Dict("page" => 1, "rowsPerPage" => 10, "sortBy" => "gas_carbon_percent", "descending" => descending))
            @test all(r["gas_carbon_percent"] === nothing for r in table_view(tab)["rows"][7:8])
        end
        zip = ZipArchives.ZipReader(tables_zip(tab.tables))
        @test sort(ZipArchives.zip_names(zip)) == ["phases.csv", "species.csv", "summary.csv"]
        @test ZipArchives.zip_readentry(zip, "summary.csv", String) == csv_text(tab.tables.summary) && stem(tab) == "grid"
    end

    @testset "Save plot" begin
        tab = open_save!(shown())
        v = save_view(tab)
        @test labels(v["layouts"]) == ["One panel", "All four, 2 × 2", "All four, in a row", "Phases present, in a row"]
        @test v["layout"] == "grid" && v["caption"] == "As shown on the Results tab" && tab.texts == Dict("width" => "170", "height" => "130", "dpi" => "300")
        choose_layout!(tab, "present")
        v = save_view(tab)
        @test v["caption"] == "Gas, Aqueous, Solid (no organic liquid at any point)" && v["summary"] == "3 panels · 190 × 65 mm · PNG"
        @test startswith(preview!(tab), "data:image/png;base64,") && isempty(tab.save_problem)
        merge!(tab.texts, Dict("width" => "100", "height" => "50", "dpi" => "100"))
        @test save_view(tab)["summary"] == "3 panels · 100 × 50 mm · PNG"
        data, name = plot_file!(tab)
        @test name == "grid_phases.png" && all(abs.(png_pixels(data) .- (100, 50) ./ 25.4 .* 100) .<= 1)
        @test export_defaults(state.settings, "present")["width_mm"] == 100 && export_defaults(state.settings, "present")["dpi"] == 100
        @test export_defaults(state.settings, "grid")["width_mm"] == 170
        # wrong values: the message says which field, and nothing is drawn
        tab.texts["width"] = "5"
        @test save_choices(tab) == "Width: enter a value from 10 to 1000 mm." && !save_view(tab)["ok"] && preview!(tab) == "" && plot_file!(tab) === nothing
        tab.texts["width"] = "100"
        tab.texts["dpi"] = ""
        @test save_choices(tab) == "Resolution: enter a value from 50 to 2400 dpi."
        # a vector format and one panel (no resolution)
        choose_layout!(tab, "one")
        tab.format, tab.texts["dpi"] = "PDF", ""
        v = save_view(tab)
        @test v["summary"] == "1 panel · 85 × 65 mm · PDF" && labels(v["panels"]) == ["Gas", "Aqueous", "Solid"]   # not the empty panel
        data, name = plot_file!(tab)
        @test name == "grid_phases.pdf" && data[1:4] == codeunits("%PDF")
        # plots with one panel only offer one panel
        tab.saving = false
        @test !save_view(tab)["open"]
        v = save_view(open_save!(set!(tab, :kind, "cge")))
        @test ids(v["layouts"]) == ["one"] && isempty(v["panels"])
    end

    @testset "markup" begin
        html = results_tab_html()
        for word in ("label=\"Run\"", "label=\"Largest 8\"", "label=\"Save plot…\"", "label=\"Download all as CSV\"", "<plotly ")
            @test occursin(word, html)
        end
    end
end
