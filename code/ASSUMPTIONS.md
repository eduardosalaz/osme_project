# Decisions not stated in the source papers

Everything the replication needed that Morales, Zugno, Pineda and Pinson (EJOR 2014,
Section 3.2), Grigg et al. (1999) and Bouffard, Galiana and Conejo (2005, Part II) do
not pin down. Each entry says what we chose, what the alternative was, and why.
The code locations are `scripts/build_data.jl`, `src/data.jl`, `src/scenarios.jl`
and `src/impd.jl`.

## 1. Generator offer blocks

1. **Block boundaries.** Grigg Table 9 lists four output levels per unit with an
   incremental heat rate at each. Block k spans from level k-1 to level k, and block 1
   starts at 0 MW. Alternative: treat the first level as a minimum output (U12: 2.4 MW,
   20% of capacity). Dropped because the paper's models are LPs with no commitment
   decisions and Table 6 only gives a capacity.
2. **Block prices.** Price of block k = incremental heat rate at level k (Btu/kWh)
   x fuel cost ($/MBtu) / 1000. This is a marginal cost; Grigg's average heat rate
   column is ignored, so no fixed online cost enters. Example: U155 block 1 =
   8265 x 1.20 / 1000 = 9.918 $/MWh. The build script asserts increasing prices and
   that sizes sum to the Table 6 capacity.

   What this leaves out. Grigg's net plant (average) heat rate is above the
   incremental one at every level because of no-load fuel. The cost a unit is charged
   in the model is the area under its incremental curve from 0 MW, so the no-load fuel
   is never charged, and block 1 extrapolates the incremental curve below the minimum
   output where Grigg does not define it. At full output the true fuel bill from the
   average heat rate exceeds the sum of the blocks by 6 to 10% (U12 20 $/h, U76 88,
   U100 230, U155 130, U197 318, U350 242); at minimum output the relative gap is
   larger (U155: 732 vs 538 $/h).

   Why it does not affect the main results. The three dispatch models are LPs without
   commitment variables, so every unit is always on and a no-load cost is a constant
   added to every model in every scenario. Dispatches, prices, cost differences and
   breaking points are unchanged. The paper's two-bus example uses marginal costs the
   same way ("the marginal cost of unit G2 is 30 $/MWh").

   Where it does matter. Table 7 profits are revenue minus marginal cost, i.e. a
   contribution margin. Charging no-load fuel would lower every unit's figure by a
   constant per hour and push more units into loss under all three models. The cost
   recovery of ConvD and ImpD covers the offered marginal cost only, which is all an
   energy-only market can guarantee; the comparison between models is unaffected.

   Alternatives rejected: pricing blocks at the average heat rate double counts; a
   fixed no-load term or a must-run first block needs commitment variables the paper's
   models do not have; a mid-segment incremental rate shifts prices by a few percent
   and departs from the paper's wording ("four incremental blocks of Table 9").
   The write-up should state under Table 7 that profits are over marginal cost.
3. **Aggregated units.** Table 6 units are aggregates (1 and 2: two U76 each; 3: three
   U100; 4: three U197; 5: five U12; 10: six U50; 11: two U155). Each block size is
   scaled by the number of physical units and the prices are kept, so an aggregate is
   one unit with four blocks. Splitting into 4n blocks gives the same LP, and the
   Table 6 reserve limits are per aggregate anyway.
4. **Fuel costs.** The paper says "the fuel costs used by Bouffard". Taken from Part II,
   Table XIV: #6 oil 2.30, #2 oil 3.00, coal 1.20, nuclear 0.60 $/MBtu. Only #6 oil and
   coal are used. Hydro has no fuel cost; irrelevant because hydro and nuclear are
   must-take at zero price.
5. **Reserves.** Table 6 has one column R, read as R+ = R-. The limit applies to the
   aggregate unit; in balancing each block also respects its own size and its
   day-ahead dispatch (r- <= p).

## 2. Network

6. **34 lines from 38 branches.** Grigg Table 12 has 38 branches, the paper says 34
   lines. The four double circuits (15-21, 18-21, 19-20, 20-23) are merged into one
   corridor with half the reactance and twice the rating. This reproduces the paper's
   count; none of the lines the paper modifies (1-5, 5-10, 7-8 raised to 350 MW;
   3-24, 9-11, 10-12 halved for Fig. 3) is a double circuit.
7. **Ratings.** Grigg gives continuous, LTE and STE ratings. The continuous ones
   (175, 400, 500 MW) are used.
7b. **Transformers.** Branches 3-24, 9-11, 9-12, 10-11 and 10-12 are the transformers
   between the 138 kV and 230 kV levels in Grigg (Table 12); the paper calls all 34
   branches lines. They are loaded as lines with Grigg's reactance and rating. In a DC
   power flow a transformer with a nominal tap is a series reactance plus a rating,
   exactly like a line: the voltage ratio acts on voltage magnitudes, which the DC model
   does not represent. The only transformer feature a DC model would see is a phase
   shift, and the RTS has no phase-shifting transformers. The distinction therefore
   exists only in the one-line diagram (`scripts/plot_network.jl`), not in the model.
8. **DC power flow.** Resistance ignored; susceptance = 100 / x on the 100 MVA base;
   bus 13 is the angle reference (arbitrary, no effect on results).
9. **Loads.** Grigg Table 5 shares x 2000 MW (stated). Single hour, no load shedding
   in the day-ahead market, shedding only in balancing at VOLL = 1000 $/MWh (stated).

## 3. Wind scenarios

10. **Correlation mapping.** The Liu and Der Kiureghian integral relating rho (Beta
    space) to rho' (normal space) is evaluated with 2D Gauss-Hermite quadrature on
    80 nodes and inverted with Brent's method. The paper only says "Gaussian
    quadrature".
11. **Scenario reduction.** Fast forward selection (Heitsch and Romisch 2003) with
    Euclidean distance in the per-unit space, so both farms weigh equally, and each
    discarded sample's probability moved to its nearest kept scenario. The paper
    names the algorithm but not the distance or the redistribution rule.
12. **Random seed.** The paper's sample cannot be recovered. Base files use seed 2014;
    `scripts/robustness.jl` repeats the sweeps over other seeds, so breaking points
    are reported as ranges.
13. **Penetration denominator.** Penetration = forecast wind / demand with equal
    capacity at both farms (stated). The forecast is the probability-weighted mean of
    the 100 reduced scenarios (about 0.903 and 0.701 per unit), not the Beta means
    (0.899 and 0.700). The difference is under 0.5% of capacity. Chosen so that the
    forecast equals what StochD expects, since the models only see the reduced set.
14. **Wind in balancing.** Spillage is free and unlimited, wind makes no balancing
    offer, and wind production cost is zero. Implied by the paper's model (2), never
    stated.

## 4. Tie-breaking (the consequential one)

15. **Tie-breaking offsets.** Units 1 and 2 are identical; units 6, 7 and 11 have the
    same block prices; both wind farms offer at 0; nuclear and hydro offer at 0. The
    day-ahead clearing therefore has many optimal dispatches, and the paper's KKT
    reformulation lets the upper level of ImpD pick the tied dispatch that is cheapest
    in expectation: the optimistic bilevel assumption, never stated in the paper. We
    add tiny offsets so every offer is distinct: must-take units at
    -1e-3 x (1 + unit/10) (priority over wind, as the paper asks), wind farms at 1e-4
    and 2e-4, every thermal block at price + unit x 1e-4. Balancing prices and all
    reported costs use the true, unperturbed prices, so the offsets only decide which
    tied dispatch is chosen. The upper level of the ImpD MILP is also priced with the
    offsets, so its objective is 1 to 2 $ below the true-price cost of the same
    dispatch; ImpD's reported cost is that of the re-clear at true prices.
    `scripts/run_rts24_notiebreak.jl` and `scripts/run_pessimistic.jl` measure what
    this choice is worth.

## 5. Formulation and solver

16. **Complementarity as SOS1.** The paper uses the Fortuny-Amat big-M form. On the
    24-bus case that form, and Gurobi's indicator form, let complementarity leak by
    about M x IntFeasTol and returned wrong caps. SOS1 sets and big-M with Gurobi's
    IntegralityFocus both give the exact solution on the whole sweep, and tolerances of
    1e-9 close the leak at the three points where it occurs; SOS1 is the default
    (`scripts/compare_formulations.jl`, `scripts/bigm_intfocus_sweep.jl`,
    `scripts/tight_tolerances.jl`).
17. **Re-clearing after the MILP.** ImpD re-clears the market at the chosen cap and
    evaluates it, so the reported cost never depends on MILP tolerances.
18. **Solver and duals.** Gurobi instead of the paper's CPLEX 12.3. Balancing prices
    are the LP duals Gurobi returns; they are not unique when a unit sits at a limit,
    so profits and the price-consistency gap depend on this while costs do not
    (`scripts/price_bounds.jl` gives the full range).

## 6. The RTS-GMLC case (not in the paper)

The paper has no 73-bus case, so every choice here is ours. The rule was to model
RTS-GMLC the way the 24-bus case is modelled, so that the two can be compared.
`scripts/build_rts_gmlc.jl` and `src/gmlc.jl`.

19. **Units kept.** Steam, combined cycle, combustion turbines, nuclear and hydro (93
    units). Solar PV, rooftop PV, CSP, storage and synchronous condensers are dropped:
    the case is one hour with wind as the only uncertain source, as in the paper.
    Consequence: a peak-demand hour is tighter here than in the full system, where
    solar would be producing. The tight variant (item 24) should be read with that in
    mind.
20. **Merged units.** Units at the same bus with identical cost data become one unit
    (46 units, 126 blocks), as the paper's Table 6 does for the RTS-79. This also
    removes most exact ties.
21. **Offer blocks.** Three blocks per unit, [0, pct_1], [pct_1, pct_2], [pct_2, 1] of
    capacity, priced at the incremental heat rate of the segment times the fuel price
    plus variable O&M. The first block extends the first incremental segment down to
    zero output: no commitment, no no-load cost, as in items 1 and 2.
22. **Must-take and regulation.** Nuclear and hydro are must-take at zero price with
    priority over wind and give no regulation, as in the paper. Thermal regulation
    limits are ramp rate x 10 minutes, at most the capacity. For the unit types the
    paper also has, this returns the paper's Table 6 values (U155 30 MW, U350 40 MW,
    two U76 40 MW). Balancing offers 1.05 x and 0.96 x, VOLL 1000 $/MWh, as in the paper.
23. **Wind scenarios.** Real outcomes instead of a fitted distribution: the hours of
    the year whose day-ahead forecast of total wind is 45 to 55% of capacity (620
    hours), each giving one joint realisation of the four farms, reduced to 100 by fast
    forward selection. The forecast used by ConvD is the mean of the scenarios (item
    13). The band is a choice: `scripts/gmlc_sensitivity.jl` repeats ConvD and StochD
    with the hours forecast at 25 to 35% and at 65 to 75%. ConvD's excess over StochD
    at high penetration is larger for the low band (16% at demand 0.9) and smaller for
    the high one (4%). NREL's forecast is poor by today's standards (RMS error 18% of
    capacity over the year), so the scenarios are much wider than the paper's.
24. **Demand level.** The bus loads of the data are the annual peak, 8550 MW. Two
    levels are run: 0.6 of peak (5130 MW), which gives the paper's ratio of load to
    conventional capacity and is reached or exceeded in 19% of the hours of RTS-GMLC's
    load series; and 0.9 (7695 MW), a stress case reached in 0.4% of the hours. The
    second was added after the first showed little difference between the designs, and
    the report says so. `scripts/gmlc_sensitivity.jl` gives ConvD against StochD for
    0.5 to 0.9: the jump the paper describes appears from 0.8 of peak (3% of hours).
25. **Tie analysis.** Without offsets the must-take priority is kept
    (`must_take_priority` in `load_gmlc`). Otherwise zero-price hydro ties with
    zero-price wind wherever the network cannot clear all the wind, which the paper
    rules out by construction.
26. **Warm start of the bilevel MILP.** On this case the MILP finds no feasible point
    unaided. It is started from the auction cleared at the best caps of a sweep and a
    pattern search (`start_caps` in `impd_milp`), and then proves optimality at all 16
    points with a limit of one hour.
