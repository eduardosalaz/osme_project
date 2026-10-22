#=
Why is ConvD non-monotone in Fig. 3 (rho = 0.75, lines 3-24, 9-11 and 10-12 halved)?
ConvD has a local minimum near 20-21%, rises to about 22.5%, then falls again.

For ConvD at each penetration from 15% to 30% (1-point steps, base scenarios, seed 2014),
this prints the cost broken down into day-ahead cost, balancing cost and load shedding,
expected energy shed and spilled, upward and downward regulation, the day-ahead wind
cleared against its forecast, and the day-ahead price range. It then lists, per
penetration, the lines at their limit in the day-ahead market and how often each line is
at its limit in real time (probability over scenarios). The same breakdown for the
uncongested network (Fig. 2b) is printed alongside so the effect of the halved lines
stands out.

Run: julia diag_bump.jl     (writes results/diag_bump.csv)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))

const SCEN_FILE = scen_file(CASES[2])     # rho = 0.75
const PENETRATIONS = 0.15:0.01:0.30
const HALVED = [(3, 24), (9, 11), (10, 12)]

"Line l as 'from-to', starred if it is one of the halved lines."
line_name(sys::System, l::Int) =
    string(sys.lines[l].from, "-", sys.lines[l].to,
           (sys.lines[l].from, sys.lines[l].to) in HALVED ? "*" : "")

"ConvD with the real-time flows kept, so line usage can be inspected."
function convd_detail(sys::System)
    clearing = clear_dayahead(sys, forecast(sys))
    n_scen, n_lines = nscen(sys), length(sys.lines)
    regulation_cost::Float64 = 0.0
    lost_load_cost::Float64 = 0.0
    shed_energy::Float64 = 0.0          # expected MWh shed
    shed_probability::Float64 = 0.0     # probability that any load is shed
    spill_energy::Float64 = 0.0
    up_energy::Float64 = 0.0
    down_energy::Float64 = 0.0
    balancing_binding_prob = zeros(n_lines)    # probability line l is at its limit in real time
    for scen in 1:n_scen
        model = new_model()
        balancing = add_balancing!(model, sys, clearing.p, scen)
        @objective(model, Min, balancing.reg + balancing.lost)
        optimize!(model)
        assert_optimal(model)
        prob_scen = sys.prob[scen]
        regulation_cost += prob_scen * value(balancing.reg)
        lost_load_cost += prob_scen * value(balancing.lost)
        shed_total = sum(value.(balancing.shed))
        shed_energy += prob_scen * shed_total
        shed_probability += shed_total > 1e-6 ? prob_scen : 0.0
        spill_energy += prob_scen * sum(value.(balancing.spill))
        up_energy += prob_scen * sum(value.(balancing.rup))
        down_energy += prob_scen * sum(value.(balancing.rdn))
        flows = value.(balancing.f)
        for l in 1:n_lines
            abs(abs(flows[l]) - sys.lines[l].cap) < 1e-4 && (balancing_binding_prob[l] += prob_scen)
        end
    end
    clearing_binding = [l for l in 1:n_lines if abs(abs(clearing.flow[l]) - sys.lines[l].cap) < 1e-4]
    return (; total = clearing.cost + regulation_cost + lost_load_cost, dacost = clearing.cost,
            reg = regulation_cost, lost = lost_load_cost, shedE = shed_energy, pshed = shed_probability,
            spillE = spill_energy, upE = up_energy, dnE = down_energy,
            wind_da = sum(clearing.pw), forecast = sum(forecast(sys)),
            λmin = minimum(clearing.λ), λmax = maximum(clearing.λ),
            da_bind = clearing_binding, rt_bind = balancing_binding_prob)
end

out_csv = open(results_path("diag_bump.csv"), "w")
println(out_csv, "network,penetration,total,dacost,balancing,lostload,shed_MWh,p_shed,spill_MWh,up_MWh,down_MWh,wind_da,wind_forecast,price_min,price_max")

for congested in (true, false)
    println("\n================ ", congested ? "CONGESTED (Fig. 3)" : "UNCONGESTED (Fig. 2b), for comparison")
    @printf("%5s %8s %8s %7s %8s | %6s %5s %6s %6s %6s | %7s %7s | %11s\n",
            "pen", "total", "DA", "bal", "shed\$", "shedMW", "Pshd", "spill", "up", "down",
            "windDA", "fcst", "DA price")
    details = []
    for penetration in PENETRATIONS
        sys = load_rts24(SCEN_FILE; penetration, congested)
        detail = convd_detail(sys)
        push!(details, (penetration, sys, detail))
        @printf("%5.2f %8.1f %8.1f %7.1f %8.1f | %6.1f %5.2f %6.1f %6.1f %6.1f | %7.1f %7.1f | %5.2f-%5.2f\n",
                penetration, detail.total, detail.dacost, detail.reg, detail.lost, detail.shedE, detail.pshed,
                detail.spillE, detail.upE, detail.dnE, detail.wind_da, detail.forecast, detail.λmin, detail.λmax)
        println(out_csv, join((congested ? "congested" : "base", penetration, detail.total, detail.dacost,
                               detail.reg, detail.lost, detail.shedE, detail.pshed, detail.spillE, detail.upE,
                               detail.dnE, detail.wind_da, detail.forecast, detail.λmin, detail.λmax), ","))
    end
    println("\n  Lines at their limit (* = halved in Fig. 3):")
    println("  pen   day-ahead                | real time, probability > 0.05")
    for (penetration, sys, detail) in details
        clearing_text = isempty(detail.da_bind) ? "none" : join(line_name.(Ref(sys), detail.da_bind), " ")
        balancing_lines = [(l, detail.rt_bind[l]) for l in eachindex(detail.rt_bind) if detail.rt_bind[l] > 0.05]
        balancing_text = isempty(balancing_lines) ? "none" :
                  join([@sprintf("%s:%.2f", line_name(sys, l), prob) for (l, prob) in balancing_lines], " ")
        @printf("  %4.2f  %-24s | %s\n", penetration, clearing_text, balancing_text)
    end
end
close(out_csv)
println("\nWrote diag_bump.csv")
