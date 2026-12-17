# Compares the plots of saved runs with Python's (manual; needs the Python app):
#
#     julia --project=julia/HTGEquilibrium/test julia/HTGEquilibrium/test/crosscheck_plots.jl [RUN_FOLDER ...]
#
# Default: every run in results/. Each plot type
# is built against temperature and pressure, with three sets of choices (see
# dump_plots.py), and for runs with more than one result at some points once more
# with all results drawn together. Texts must be equal, values equal to 1e-9 relative.
using HTGEquilibrium, JSON
using HTGEquilibrium: OrderedDict

const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const PB = PlotBuild
folders = isempty(ARGS) ? saved_runs(joinpath(REPO, "results")) : abspath.(ARGS)
python = JSON.parse(read(setenv(`uv run python $(joinpath(@__DIR__, "dump_plots.py")) $folders`; dir=REPO), String))

close(a, b) = (b === nothing && isnan(a)) || (b !== nothing && isapprox(a, b; rtol=1e-9, atol=1e-12))
closes(a, b) = length(a) == length(b) && all(close(x, y) for (x, y) in zip(a, b))

function differences(spec, py)
    out = String[]
    check(what, a, b) = a == b || push!(out, "$what: $(repr(a)) instead of $(repr(b))")
    check("title", spec.title, py["title"]); check("message", spec.message, py["message"])
    check("grid", [spec.rows, spec.cols], py["rows"] |> r -> [r, py["cols"]])
    check("line styles", [[s.dash, s.label] for s in spec.line_styles], py["line_styles"])
    check("panels", length(spec.panels), length(py["panels"]))
    for (p, q) in zip(spec.panels, py["panels"])
        for (a, k) in ((p.title, "title"), (p.x_label, "x_label"), (p.y_label, "y_label"), (p.log, "log"), (p.empty_message, "empty"), (p.key, "key"))
            check("$(p.title) $k", a, q[k])
        end
        check("$(p.title) cut-off", [v.label for v in p.vlines], [v[2] for v in q["vlines"]])
        check("$(p.title) shaded ranges", length(p.bands), length(q["bands"]))
        all(closes([b.x0, b.x1], c) for (b, c) in zip(p.bands, q["bands"])) || push!(out, "$(p.title): other shaded ranges")
        check("$(p.title) series", [s.name for s in p.series], [s["name"] for s in q["series"]])
        for (s, r) in zip(p.series, q["series"])
            closes(s.x, r["x"]) && closes(s.y, r["y"]) || push!(out, "$(p.title) $(s.name): other values")
            check("$(p.title) $(s.name) look", Any[s.colour, s.key, s.marker, s.lines, s.legend, s.dash],
                  Any[r["colour"], r["key"], r["marker"], r["lines"], r["legend"], r["dash"]])
        end
        if p.heatmap !== nothing
            h, g = p.heatmap, q["heatmap"]
            check("map texts", (h.x, h.y, h.colourbar), (g["x"], g["y"], g["colourbar"]))
            all(closes(h.z[i, :], g["z"][i]) for i in axes(h.z, 1)) || push!(out, "map: other values")
        end
    end
    return out
end

"""Every result of the run drawn together."""
function compared(kind, t, options)
    labels = sort!(unique(l for l in Quantities.texts(t.alternatives, "result") if l != "A"))
    alt = t.alternatives
    points = Dict(l => unique((T, P) for (T, P, r) in zip(alt["T_C"], alt["P_bar"], alt["result"]) if r == l) for l in labels)
    others = OrderedDict(l => with_choices(t, Dict(p => l for p in points[l])) for l in labels)
    return PB.compare_plot(kind, with_choices(t, Dict()), others, points, options)
end

bad = total = 0
for run in python
    t = load_saved(run["folder"])
    s_a = t.case === nothing ? nothing : feed_fractions(t.case.feed, (m = Quantities.molar_masses(t.species); m["water"] = HTGEquilibrium.water_molar_mass(); n -> m[n]))
    s, a = something(s_a, (nothing, 0.0))
    c = t.case === nothing ? nothing : t.case.comparison
    measured = t.comparison === nothing || c === nothing || isempty(c) ? nothing :
        PB.Measured(; table=t.comparison, quantity=get(c, "quantity", "mol_per_kg_dry_feed"), label=get(c, "label", "Measured"))
    diffs = Dict{String,Vector{String}}()
    s === run["s"] || close(s, run["s"]) || (diffs["feed fractions"] = ["$s, $a"])
    collect(pairs(PB.run_colours(t.species))) == [k => v for (k, v) in run["colours"]] || (diffs["colours"] = [""])
    PB.species_choices(t.species) == run["choices"] || (diffs["species"] = [""])
    collect(pairs(PB.map_items(t))) == [k => v for (k, v) in run["map_items"]] || (diffs["map items"] = [""])
    for p in run["plots"]
        options = PB.PlotOptions(; x_axis=p["x_axis"], t_unit=p["t_unit"], p_unit=p["p_unit"], s, a, measured,
                                 cutoff_C=t.case === nothing ? nothing : t.case.aqueous_cutoff_C, (Symbol(k) => v for (k, v) in p["choices"])...)
        d = differences(p["compare"] ? compared(p["kind"], t, options) : PB.build_plot(p["kind"], t, options), p["spec"])
        isempty(d) || (diffs["$(p["compare"] ? "comparison, " : "")$(p["kind"]) against $(p["x_axis"]), $(p["p_unit"])"] = d)
        global total += 1
    end
    println(relpath(run["folder"], REPO), ": ", length(run["plots"]), " plots, ", isempty(diffs) ? "all the same" : "$(length(diffs)) differ")
    for (k, d) in diffs, line in first(d, 4)
        println("    ", k, ": ", line)
    end
    global bad += length(diffs)
end
println(bad == 0 ? "All $total plots are the same as Python's." : "$bad differences in $total plots.")
exit(bad == 0 ? 0 : 1)
