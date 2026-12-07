#=
How many vertices the worst-case enumeration of src/ties.jl visits, at the optimistic
ImpD cap of every sweep point without tie-breaking offsets (the caps of
results/results_pessimistic.csv), and whether doubling the random directions changed
the maximum. Reported for the report's Section 4.1.

Run: julia count_vertices.jl        (writes results/count_vertices.csv)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))

out = open(results_path("count_vertices.csv"), "w")
println(out, "case,penetration,cap5,cap7,free_blocks,vertices,converged,seconds")
@printf("%-24s %5s %7s %7s %5s %8s %9s %6s\n", "case", "pen", "cap5", "cap7", "free", "vertices", "converged", "t (s)")
total_vertices, n_unconverged = 0, 0
for row in read_csv(results_path("results_pessimistic.csv"))
    global total_vertices, n_unconverged
    case = CASES[findfirst(c -> c.label == row["case"], CASES)]
    penetration = num(row["penetration"])
    sys = load_case(case, penetration; tiebreak = false)
    cap = [num(row["cap_opt5"]), num(row["cap_opt7"])]
    face = face_bounds(sys, cap)
    seconds = @elapsed pess = pessimistic_inner(sys, cap; face)
    total_vertices += pess.nvert; n_unconverged += !pess.converged
    @printf("%-24s %5.3f %7.1f %7.1f %5d %8d %9s %6.1f\n", row["case"], penetration, cap..., length(face.free),
            pess.nvert, pess.converged ? "yes" : "NO", seconds)
    println(out, join((row["case"], penetration, cap..., length(face.free), pess.nvert, pess.converged, seconds), ","))
    flush(out)
end
close(out)
@printf("\n%d vertices in all, %d points where doubling the directions changed the maximum\n", total_vertices, n_unconverged)
println("Wrote count_vertices.csv")
