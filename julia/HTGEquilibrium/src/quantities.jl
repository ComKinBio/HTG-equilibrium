"""
Quantities shown on the Results tab, computed from the saved result tables
(Python: htg/quantities.py).

The tables written by a run (species.csv, phases.csv, summary.csv) give amounts
per kg of dry feed (solids including ash). With

    s = solids / total feed      (total feed = solids + water)
    a = ash / solids

(`feed_fractions` gives s and a of a run's feed), the other bases follow by
plain scaling:

    per kg total feed          = per kg dry feed * s
    per kg dry, ash-free feed  = per kg dry feed / (1 - a)

Long tables are vectors of `Amount`: (T, P, phase, species, value) with T in °C
and P in bar. Nothing here depends on the GUI or the solver.
"""
module Quantities

using ..HTGEquilibrium: DataTable, OrderedDict, ValueError, nrows, _tofloat, _isnull

const WATER = "water"
"""Amounts at or below this (mol / mol C) count as "none" (solver noise is ~1e-10)."""
const TINY = 1e-8

const BASES = OrderedDict("total" => "total feed", "dry" => "dry feed", "daf" => "dry ash-free feed")
const BASIS_OPTIONS = OrderedDict("total" => "total feed (solids + water)", "dry" => "dry feed (solids incl. ash)",
                                  "daf" => "dry, ash-free feed")
const AMOUNTS = OrderedDict("mol" => "mol", "g" => "g")
const NO_TOTAL_MASS = "This run has no total mass."

const _AMOUNT_COLUMNS = Dict("mol" => "mol_per_kg_dry_feed", "g" => "g_per_kg_dry_feed")

"""A quantity that cannot be computed, with the reason for the user."""
struct QuantityError <: ValueError
    msg::String
end

"""One value of a long table; P is NaN in measured data without pressures."""
struct Amount
    T::Float64
    P::Float64
    phase::String
    species::String
    value::Float64
end

"""Column `c` of a table as floats (missing = NaN); empty when the table has no such column."""
floats(t::DataTable, c) = haskey(t, c) ? Float64[_tofloat(v) for v in t[c]] : Float64[]
"""Column `c` of a table as texts; empty when the table has no such column."""
texts(t::DataTable, c) = haskey(t, c) ? String[_isnull(v) ? "" : string(v) for v in t[c]] : String[]

"""Factor from "per kg dry feed" to the basis "total", "dry" or "daf"."""
function basis_factor(basis, s=nothing, a=0.0)
    basis == "dry" && return 1.0
    if basis == "total"
        s === nothing && throw(QuantityError(NO_TOTAL_MASS))
        return Float64(s)
    elseif basis == "daf"
        0 <= a < 1 || throw(QuantityError("The ash fraction must be at least 0 and below 1, not $a."))
        return 1 / (1 - a)
    end
    throw(QuantityError("Unknown basis \"$basis\"."))
end

""""mol / kg total feed" and similar."""
amount_unit(amount="mol", basis="dry") = "$(AMOUNTS[amount]) / kg $(BASES[basis])"

# ---------------------------------------------------------------- amounts
"""Amount of every (phase, species) in the chosen unit."""
function amounts(species::DataTable, amount="mol", basis="dry", s=nothing, a=0.0)
    factor = basis_factor(basis, s, a)
    return [Amount(T, P, phase, name, v * factor)
            for (T, P, phase, name, v) in zip(floats(species, "T_C"), floats(species, "P_bar"), texts(species, "phase"),
                                              texts(species, "species"), floats(species, _AMOUNT_COLUMNS[amount]))]
end

"""Amount of each species summed over all phases (phase "")."""
function total_amounts(species::DataTable, amount="mol", basis="dry", s=nothing, a=0.0)
    sums = OrderedDict{Tuple{Float64,Float64,String},Float64}()
    for r in amounts(species, amount, basis, s, a)
        key = (r.T, r.P, r.species)
        sums[key] = get(sums, key, 0.0) + r.value
    end
    return [Amount(T, P, "", name, v) for ((T, P, name), v) in sums]
end

"""
Gas-phase composition in mol % (`by = "mol"`) or mass % ("mass"), normalised
over the gas at each point; with `exclude_water` the water is left out before
(dry gas).
"""
function gas_composition(species::DataTable, by="mol", exclude_water=false)
    gas = filter(r -> r.phase == "gas" && !(exclude_water && r.species == WATER), amounts(species, by == "mol" ? "mol" : "g"))
    totals = Dict{Tuple{Float64,Float64},Float64}()
    for r in gas
        totals[(r.T, r.P)] = get(totals, (r.T, r.P), 0.0) + r.value
    end
    return [Amount(r.T, r.P, "gas", r.species, totals[(r.T, r.P)] > 0 ? 100 * r.value / totals[(r.T, r.P)] : NaN) for r in gas]
end

"""Share of feed carbon in each phase [%] (species "")."""
phase_carbon(phases::DataTable) =
    [Amount(T, P, phase, "", v) for (T, P, phase, v) in
     zip(floats(phases, "T_C"), floats(phases, "P_bar"), texts(phases, "phase"), floats(phases, "carbon_percent"))]

"""Column `column` of the summary at the solved points, e.g. "gas_carbon_percent"
(carbon gasification efficiency: only gas-phase carbon counts)."""
function summary_values(summary::DataTable, column)
    solved = solved_mask(summary)
    return [Amount(T, P, "", column, v) for (T, P, v, ok) in
            zip(floats(summary, "T_C"), floats(summary, "P_bar"), floats(summary, column), solved) if ok]
end

# ---------------------------------------------------------------- profiles along one axis
"""Which rows of the summary are solved points."""
solved_mask(summary::DataTable) =
    haskey(summary, "status") ? [s == "solved" for s in texts(summary, "status")] : trues(isempty(summary) ? 0 : nrows(summary))
n_solved(summary::DataTable) = count(solved_mask(summary))

"""Numerically equal grid values."""
same(a, b) = abs(a - b) <= 1e-9 + 1e-9 * abs(b)

"""Sorted values of "T_C" or "P_bar" in the run."""
grid_values(summary::DataTable, axis) = sort!(unique(filter(!isnan, floats(summary, axis))))

"""The T ("T_C") or P ("P_bar") of a value."""
on(r::Amount, axis) = axis == "T_C" ? r.T : r.P

"""
Values along one axis (`x`) for some `keys`; `y[key]` is NaN at failed or
unfinished points and 0 where the key is missing at a solved point.
"""
struct Profile
    x::Vector{Float64}
    y::OrderedDict{String,Vector{Float64}}
end

"""
    profile(long, summary, axis, fixed, keys; key=r -> r.species) -> Profile

Values along `axis` ("T_C" or "P_bar") at the value `fixed` of the other one.
"""
function profile(long, summary::DataTable, axis, fixed, keys; key=r -> r.species)
    other = axis == "T_C" ? "P_bar" : "T_C"
    solved = Dict{Float64,Bool}()
    for (x, o, ok) in zip(floats(summary, axis), floats(summary, other), solved_mask(summary))
        (fixed === nothing || same(o, fixed)) && (solved[x] = get(solved, x, false) || ok)
    end
    grid = sort!(collect(Base.keys(solved)))
    y = OrderedDict{String,Vector{Float64}}(String(k) => [solved[x] ? 0.0 : NaN for x in grid] for k in keys)
    for r in long
        (fixed === nothing || same(on(r, other), fixed)) || continue
        column = get(y, key(r), nothing)
        i = searchsortedfirst(grid, on(r, axis))
        (column === nothing || i > length(grid) || grid[i] != on(r, axis) || !solved[grid[i]]) && continue
        column[i] += r.value
    end
    return Profile(grid, y)
end

"""The `n` species with the largest maximum value (water left out), largest first."""
function largest(long, n=8)
    peak = OrderedDict{String,Float64}()
    for r in long
        (r.species == WATER || isnan(r.value)) && continue
        peak[r.species] = max(get(peak, r.species, -Inf), r.value)
    end
    names = sort!(collect(Base.keys(peak)); by=k -> -peak[k], alg=MergeSort)
    return first(filter(k -> peak[k] > 0, names), n)
end

"""True when the phase has no amount (above `TINY` mol / mol C) at the points where `keep(T, P)`."""
function phase_is_empty(species::DataTable, phase, keep=(T, P) -> true)
    return !any(zip(floats(species, "T_C"), floats(species, "P_bar"), texts(species, "phase"), floats(species, "mol_per_mol_C"))) do (T, P, p, v)
        p == phase && v > TINY && keep(T, P)
    end
end

"""(phase, species) pairs with an amount somewhere in the run."""
present_species(species::DataTable) =
    unique((p, s) for (p, s, v) in zip(texts(species, "phase"), texts(species, "species"), floats(species, "mol_per_mol_C")) if v > TINY)

# ---------------------------------------------------------------- measured data
"""
Measured (reference) data in the plotted amount unit; values that cannot be
converted are left out.

- `table`: T_C (optionally P_bar) and "phase:species" columns (comparison.csv)
- `quantity`: its unit, "mol_per_mol_C", "mol_per_kg_dry_feed" or "g_per_kg_dry_feed"
- `species`: the run's species table (gives the feed carbon and the molar masses)
"""
function measured_amounts(table::DataTable, quantity, species::DataTable, amount="mol", basis="dry", s=nothing, a=0.0)
    factor = basis_factor(basis, s, a)
    per_C, masses = feed_carbon_per_kg(species), molar_masses(species)
    T = floats(table, "T_C")
    P = haskey(table, "P_bar") ? floats(table, "P_bar") : fill(NaN, length(T))
    out = Amount[]
    for column in table.columns
        (column in ("T_C", "P_bar") || !occursin(':', column)) && continue
        phase, name = split(column, ':'; limit=2)
        mass = get(masses, name, nothing)
        scale = if quantity == "mol_per_mol_C"
            per_C
        elseif quantity == "mol_per_kg_dry_feed" || (quantity == "g_per_kg_dry_feed" && amount == "g")
            1.0
        elseif quantity == "g_per_kg_dry_feed"
            mass === nothing ? nothing : 1 / mass
        end
        amount == "g" && quantity != "g_per_kg_dry_feed" && (scale = scale === nothing || mass === nothing ? nothing : scale * mass)
        scale === nothing && continue
        append!(out, (Amount(t, p, phase, name, v * scale * factor) for (t, p, v) in zip(T, P, floats(table, column)) if !isnan(v)))
    end
    return out
end

function _median(v)
    v = sort(v)
    n = length(v)
    return isodd(n) ? v[(n+1)÷2] : (v[n÷2] + v[n÷2+1]) / 2
end

"""mol of feed carbon per kg dry feed (= mol_per_kg_dry_feed / mol_per_mol_C), or `nothing`."""
function feed_carbon_per_kg(species::DataTable)
    ratios = [kg / c for (kg, c) in zip(floats(species, "mol_per_kg_dry_feed"), floats(species, "mol_per_mol_C")) if c > TINY]
    return isempty(ratios) ? nothing : _median(ratios)
end

"""{species name => g/mol} from the species table."""
function molar_masses(species::DataTable)
    ratios = OrderedDict{String,Vector{Float64}}()
    for (name, g, mol) in zip(texts(species, "species"), floats(species, "g_per_kg_dry_feed"), floats(species, "mol_per_kg_dry_feed"))
        mol > 0 && push!(get!(ratios, name, Float64[]), g / mol)
    end
    return Dict{String,Float64}(name => _median(v) for (name, v) in ratios)
end

end # module Quantities
