using HDF5
using Printf

base = "/home/myusername/Documents/mesa/mesa-work/new_version"
runs = [
    "10m-ours_reduction",
    "20m-ours_reduction",
    "30m-ours_reduction",
    "40m-ours_reduction",
    "50m-ours_reduction",
    "60m-ours_reduction",
    "70m-ours_reduction",
    "80m-ours_reduction",
    "90m-ours_reduction",
    "100m-ours_reduction",
    "30m-normal_reduction",
    "30m-normal_reduction_default",
    "30m-normal_reduction_post",
    "20m-ours_reduction_suite",
    "100m-ours_reduction_suite",
]

for r in runs
    p = joinpath(base, r, "LOGS", "history.h5")
    isfile(p) || (println(rpad(r, 32), " NO history.h5"); continue)
    h = h5open(p, "r")
    names = String.(read(h["column_names"]))
    data = Float64.(read(h["data"]))
    close(h)
    im = findfirst(==("model_number"), names)
    ia = findfirst(==("star_age"), names)
    ic = findfirst(==("center_h1"), names)
    is = findfirst(==("star_mass"), names)
    nrow = size(data, 2)
    @printf("%-32s rows=%6d final_model=%8.0f age=%9.3g Myr Xc=%.4f mass=%.2f\n",
            r, nrow, data[im, end], data[ia, end] / 1e6, data[ic, end], data[is, end])
end
