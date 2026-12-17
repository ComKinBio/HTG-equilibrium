# Hand-made result tables for the plot tests (Python: make_tables in
# tests/test_plot_core.py): 300, 400, 450 (failed) and 500 °C, no organic liquid.
module PlotTables

using HTGEquilibrium
using HTGEquilibrium: OrderedDict

export make_tables, AMOUNTS

const FEED_C = 40.0   # mol feed carbon per kg dry feed
const MW = Dict("water" => 18.0, "carbon dioxide" => 44.0, "hydrogen" => 2.0, "methane" => 16.0, "carbon" => 12.0)
const N_C = Dict("water" => 0, "carbon dioxide" => 1, "hydrogen" => 0, "methane" => 1, "carbon" => 1)
"""T => {(phase, species) => mol / kg dry feed}."""
const AMOUNTS = OrderedDict(
    300 => OrderedDict(("gas", "water") => 50.0, ("gas", "carbon dioxide") => 10.0, ("gas", "hydrogen") => 2.0,
                       ("aqueous", "water") => 400.0, ("aqueous", "carbon dioxide") => 5.0, ("solid", "carbon") => 20.0),
    400 => OrderedDict(("gas", "water") => 300.0, ("gas", "carbon dioxide") => 20.0, ("gas", "hydrogen") => 5.0,
                       ("gas", "methane") => 10.0, ("aqueous", "water") => 100.0, ("aqueous", "carbon dioxide") => 2.0,
                       ("solid", "carbon") => 8.0),
    500 => OrderedDict(("gas", "water") => 450.0, ("gas", "carbon dioxide") => 25.0, ("gas", "hydrogen") => 15.0,
                       ("gas", "methane") => 15.0))

"""A `RunTables` of `amounts` at the pressures `P`; unknown species weigh 10 g/mol and hold one C."""
function make_tables(amounts=AMOUNTS; P=240.0, failed=(450,), label="made", kwargs...)
    species, phases, summary = (OrderedDict{String,Any}[] for _ in 1:3)
    for p in P, T in sort!([collect(keys(amounts)); failed...])
        point = ("T_C" => Float64(T), "P_bar" => Float64(p))
        if T in failed
            push!(summary, OrderedDict{String,Any}(point..., "status" => "failed", "gibbs_J_per_mol_C" => NaN, "gas_carbon_percent" => NaN))
            continue
        end
        carbon = OrderedDict("gas" => 0.0, "aqueous" => 0.0, "organic_liquid" => 0.0, "solid" => 0.0)
        for ((phase, name), mol) in amounts[T]
            n_C = get(N_C, name, 1)
            push!(species, OrderedDict{String,Any}(point..., "phase" => phase, "group" => phase == "aqueous" ? "aqueous neutrals" : phase,
                "species" => name, "formula" => "", "mol_per_mol_C" => mol / FEED_C, "mol_per_kg_dry_feed" => mol,
                "g_per_kg_dry_feed" => mol * get(MW, name, 10.0), "carbon_mol_per_kg_dry_feed" => mol * n_C,
                "molality_mol_per_kg_water" => NaN))
            carbon[phase] += mol * n_C
        end
        total = sum(values(carbon))
        for (phase, c) in carbon
            push!(phases, OrderedDict{String,Any}(point..., "phase" => phase, "mol_per_mol_C" => 0.0, "g_per_kg_dry_feed" => 0.0,
                                                  "carbon_percent" => 100c / total, "gibbs_J_per_mol_C" => 0.0))
        end
        push!(summary, OrderedDict{String,Any}(point..., "status" => "solved", "gibbs_J_per_mol_C" => -1e6,
                                               "gas_carbon_percent" => 100carbon["gas"] / total))
    end
    return RunTables(label, nothing, DataTable(summary), DataTable(species), DataTable(phases); kwargs...)
end

end
