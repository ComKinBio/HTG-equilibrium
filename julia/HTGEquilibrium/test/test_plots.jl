# The quantities, plot specifications and plot builders of the Results tab
# (Python: tests/test_plot_core.py), on hand-made tables. The plots of saved
# runs are compared with Python's by crosscheck_plots.jl.
using Test
using HTGEquilibrium
using HTGEquilibrium: OrderedDict
isdefined(Main, :PlotTables) || include("plot_tables.jl")
using Main.PlotTables: make_tables, AMOUNTS, FEED_C, MW

const Q, PS, PB = Quantities, PlotSpecs, PlotBuild

at_(long, T, name, phase=nothing) =
    sum((r.value for r in long if r.T == T && r.species == name && (phase === nothing || r.phase == phase)); init=0.0)
named(panel) = Dict(s.name => s for s in panel.series)

@testset "plots" begin
    t = make_tables()

    @testset "amounts in every unit and basis" begin
        s, a = 0.2, 0.1
        @test at_(Q.amounts(t.species, "mol", "dry"), 400, "carbon dioxide", "gas") == 20
        @test at_(Q.amounts(t.species, "mol", "total", s, a), 400, "carbon dioxide", "gas") ≈ 20s
        @test at_(Q.amounts(t.species, "mol", "daf", s, a), 400, "carbon dioxide", "gas") ≈ 20 / (1 - a)
        @test at_(Q.amounts(t.species, "g", "total", s, a), 400, "carbon dioxide", "gas") ≈ 20 * 44 * s
        @test_throws "no total mass" Q.amounts(t.species, "mol", "total", nothing, a)
        @test Q.amount_unit("g", "daf") == "g / kg dry ash-free feed" && Q.amount_unit("mol", "total") == "mol / kg total feed"
        total = Q.total_amounts(t.species, "mol", "total", 0.5)
        @test at_(total, 300, "carbon dioxide") ≈ 15 * 0.5 && at_(total, 300, "water") ≈ 450 * 0.5
        @test count(r -> r.T == 300 && r.species == "carbon dioxide", total) == 1
        @test isempty(Q.amounts(DataTable())) && isempty(Q.molar_masses(DataTable()))
    end

    @testset "gas composition by $by, dry gas $dry" for by in ("mol", "mass"), dry in (false, true)
        here = Dict(r.species => r.value for r in Q.gas_composition(t.species, by, dry) if r.T == 400)
        weight = Dict(k => v * (by == "mass" ? MW[k] : 1) for (k, v) in
                      ("water" => 300.0, "carbon dioxide" => 20.0, "hydrogen" => 5.0, "methane" => 10.0) if !(dry && k == "water"))
        @test keys(here) == keys(weight) && sum(values(here)) ≈ 100
        @test all(here[k] ≈ 100 * w / sum(values(weight)) for (k, w) in weight)
    end

    @testset "carbon gasification efficiency: gas-phase carbon only" begin
        # at 300 °C gas 10, aqueous 5, solid 20 mol C
        spec = PB.build_plot("cge", t)
        @test spec.panels[1].series[1].y[1:2] ≈ [100 * 10 / 35, 100 * 30 / 40] && isnan(spec.panels[1].series[1].y[3])
        @test spec.title == "Carbon gasification efficiency · % · 240 bar"
    end

    @testset "profiles: gaps at failed points, zeros where a species is missing" begin
        gas = filter(r -> r.phase == "gas", Q.amounts(t.species))
        p = Q.profile(gas, t.summary, "T_C", 240.0, ["methane"])
        @test p.x == [300, 400, 450, 500] && isequal(p.y["methane"], [0, 10, NaN, 15])
        @test Q.n_solved(t.summary) == 3 && Q.grid_values(t.summary, "P_bar") == [240]
    end

    @testset "measured data" begin
        table = DataTable([OrderedDict{String,Any}("T_C" => 400.0, "gas:carbon dioxide" => 0.5)])
        convert_(quantity, amount) = only(Q.measured_amounts(table, quantity, t.species, amount, "total", 0.5)).value
        @test convert_("mol_per_mol_C", "g") ≈ 0.5 * FEED_C * 44 * 0.5
        @test convert_("mol_per_mol_C", "mol") ≈ 0.5 * FEED_C * 0.5
        @test convert_("g_per_kg_dry_feed", "mol") ≈ 0.5 / 44 * 0.5 && convert_("g_per_kg_dry_feed", "g") ≈ 0.25
        table = DataTable([OrderedDict{String,Any}("T_C" => T, "gas:carbon dioxide" => v, "gas:methane" => NaN) for (T, v) in ((300.0, 9.0), (400.0, 21.0))])
        o(; kw...) = PB.PlotOptions(; measured=PB.Measured(; table, label="Experiment"), kw...)
        spec = PB.build_plot("phases", t, o())
        marks = filter(s -> s.measured, spec.panels[1].series)
        @test marks[1].y == [9, 21] && marks[1].marker == "square-open" && !marks[1].lines && !marks[1].legend
        @test marks[end].name == "Experiment" && marks[end].legend && length(marks) == 2
        @test !any(s -> s.measured, spec.panels[2].series)
        @test "carbon dioxide, gas (Experiment)" in keys(named(PB.build_plot("total", t, o()).panels[1]))
        # against pressure: only with a pressure column
        @test !any(s -> s.measured, PB.build_plot("total", t, o(x_axis="P")).panels[1].series)
    end

    @testset "amount in each phase, and the layouts of plot files" begin
        spec = PB.build_plot("phases", t, PB.PlotOptions(basis="total", s=0.15))
        @test spec.title == "Amount in each phase · mol / kg total feed · 240 bar"
        @test [p.title for p in spec.panels] == ["Gas", "Aqueous", "Solid", "Organic liquid"] && (spec.rows, spec.cols) == (2, 2)
        @test isempty.(spec.panels) == [false, false, false, true]
        @test spec.panels[4].empty_message == "No organic liquid at any point"
        gas = named(spec.panels[1])
        @test !haskey(gas, "water")   # off at first
        @test isequal(round.(gas["carbon dioxide"].y; digits=12), [1.5, 3.0, NaN, 3.75])
        options = PS.layout_options(spec)
        @test collect(keys(options)) == ["one", "grid", "row", "present"]
        @test options["present"] == "Gas, Aqueous, Solid (no organic liquid at any point)"
        @test PS.layout_panels(spec, "present") == ([1, 2, 3], 1, 3) && PS.layout_panels(spec, "grid") == ([1, 2, 3, 4], 2, 2)
        @test PS.layout_panels(spec, "one", 2) == ([2], 1, 1) && PS.layout_panels(spec, "row") == ([1, 2, 3, 4], 1, 4)
        @test PS.summary_line(spec, "present", 190, 65.5, "pdf") == "3 panels · 190 × 65.5 mm · PDF"
        @test PS.summary_line(spec, "one", 85, 65, "PNG") == "1 panel · 85 × 65 mm · PNG"
        for kind in ("gas", "cge", "carbon", "total")
            @test collect(keys(PS.layout_options(PB.build_plot(kind, t)))) == ["one"]
        end
        full = make_tables(OrderedDict(T => merge(items, OrderedDict(("organic_liquid", "methane") => 1.0)) for (T, items) in AMOUNTS))
        @test collect(keys(PS.layout_options(PB.build_plot("phases", full)))) == ["one", "grid", "row"]
    end

    @testset "colours" begin
        style(colour, theme="Default"; dash=nothing) = PS.resolve_style(PS.Series(; x=[], y=[], name="a", colour, dash), theme)
        @test style(0) == ("#1f77b4", "solid") && style(8) == ("#1f77b4", "dash") && style(16) == ("#1f77b4", "dot") &&
              style(28) == (PS.palette("Default")[5], "dashdot")
        @test style(8, "Set3") == (PS.PALETTES["Set3"][9], "solid") && style(8; dash="dashdot")[2] == "dashdot"
        @test style(PS.NEUTRAL) == (PS.NEUTRAL, "solid") && style(0, "no such theme") == ("#1f77b4", "solid")
        names = ["s$i" for i in 0:9]   # more species than colours
        many = make_tables(OrderedDict(300 => OrderedDict(("gas", n) => 20.0 - i for (i, n) in enumerate(names))); failed=())
        spec = PB.build_plot("total", many, PB.PlotOptions(species=names))
        @test [PS.resolve_style(s)[2] for s in spec.panels[1].series] == [fill("solid", 8); fill("dash", 2)]
        # a species keeps its colour in every plot and panel; water is last
        o = PB.PlotOptions(species=["carbon dioxide", "hydrogen", "methane", "carbon"])
        seen = Dict{String,Set}()
        for kind in PB.SPECIES_PLOTS, panel in PB.build_plot(kind, t, o).panels, s in panel.series
            push!(get!(seen, s.key, Set()), s.colour)
        end
        @test length(seen) == 4 && all(c -> length(c) == 1, values(seen))
        colours = PB.run_colours(t.species)
        @test colours["water"] == maximum(values(colours)) && PB.species_choices(t.species) == collect(keys(colours))
        @test length(PS.PALETTES) == 9 && PS.THEME_LABELS["Set3"] == "Set3 (light)"
    end

    @testset "largest species, water, log scale" begin
        @test PB.largest_species("total", t, PB.PlotOptions(), 2) == ["carbon dioxide", "carbon"]
        @test haskey(named(PB.build_plot("total", t, PB.PlotOptions(include_water=true)).panels[1]), "water")
        @test !haskey(named(PB.build_plot("gas", t, PB.PlotOptions(include_water=true, exclude_water=true)).panels[1]), "water")
        spec = PB.build_plot("total", t, PB.PlotOptions(log=true, species=["methane"]))
        @test spec.panels[1].log && isequal(spec.panels[1].series[1].y, [NaN, 10, NaN, 15])
    end

    @testset "units, the aqueous cut-off, a pressure axis and the map" begin
        spec = PB.build_plot("phases", t, PB.PlotOptions(cutoff_C=390.0, t_unit="K", p_unit="MPa"))
        @test endswith(spec.title, " · 24 MPa")
        gas, aqueous = spec.panels
        @test gas.x_label == "Temperature [K]" && gas.series[1].x[1] ≈ 573.15 && isempty(gas.vlines)
        @test aqueous.vlines[1].x ≈ 663.15 && aqueous.vlines[1].label == "aqueous removed ≥ 663.15 K"
        @test PS.x_extent(gas) == (573.15, 773.15) && PS.x_extent(spec.panels[4]) === nothing
        @test isempty(PB.build_plot("carbon", t, PB.PlotOptions(cutoff_C=600.0)).panels[1].vlines)   # outside the plot

        both = make_tables(; P=(240.0, 300.0))
        spec = PB.build_plot("total", both, PB.PlotOptions(x_axis="P", fixed=400.0, cutoff_C=390.0, t_unit="K", p_unit="MPa"))
        @test spec.panels[1].x_label == "Pressure [MPa]" && spec.panels[1].series[1].x ≈ [24, 30] && isempty(spec.panels[1].vlines)
        @test endswith(spec.title, " · 673.15 K")
        @test PB.map_available(both.summary) && !PB.map_available(t.summary)
        map_(item; kw...) = only(PB.build_plot("map", both, PB.PlotOptions(; map_item=item, kw...)).panels).heatmap
        h = map_("species:gas:methane")
        @test h.x == ["300", "400", "450", "500"] && h.y == ["240", "300"] && h.colourbar == "mol / kg dry feed"
        @test isequal(h.z, [0 10 NaN 15; 0 10 NaN 15])
        @test map_("gas_carbon_percent").z[1, 1] ≈ 100 * 10 / 35 && map_("carbon:solid").z[2, 1] ≈ 100 * 20 / 35
        @test map_("gibbs_J_per_mol_C"; p_unit="Pa").y == ["2.4e7", "3e7"]
        items = PB.map_items(both, "g", "total")
        @test items["species:gas:methane"] == "methane, gas [g / kg total feed]" && items["carbon:organic_liquid"] == "Carbon in organic liquid [% of feed carbon]"
        @test PB.build_plot("map", both, PB.PlotOptions(map_item="species:gas:methane")).title == "T–P map · methane, gas"
    end

    @testset "no solved point: a message in every plot" begin
        empty = RunTables("new", nothing, DataTable(), DataTable(), DataTable())
        failed = make_tables(OrderedDict{Int,Any}(); failed=(300, 400))
        for tables in (empty, failed), kind in keys(PB.PLOTS)
            spec = PB.build_plot(kind, tables)
            @test spec.message == PB.NO_POINTS && isempty(only(spec.panels))
        end
        @test isempty(PB.run_colours(DataTable())) && PB.fixed_value(empty, PB.PlotOptions()) === nothing
    end

    @testset "saved runs, newest first" begin
        root = mktempdir()
        @test isempty(saved_runs(joinpath(root, "none")))
        mkpath(joinpath(root, "no_summary"))
        for name in ("old", joinpath("sub", "new"))
            write(joinpath(mkpath(joinpath(root, name)), "summary.csv"), "T_C\n")
            sleep(0.05)
        end
        @test saved_runs(root) == [joinpath(root, "sub", "new"), joinpath(root, "old")]
    end
end
