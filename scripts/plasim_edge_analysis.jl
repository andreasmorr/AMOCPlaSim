"""
    plasim_edge_analysis.jl

Analyze PlaSim box-salinity edge-state trajectories for current (360 ppm) and
preindustrial (285 ppm) CO2.

For each CO2 level the script:
  1. Loads all NetCDF edge-track files into a DataFrame.
  2. Classifies each trajectory as converging to AMOC-on or AMOC-off.
  3. Loads attractor positions from converged `_on.etc.nc` / `_off.etc.nc` files.
  4. Loads the edge-state position from the converged `_ed.etc.nc` file.
  5. Computes convergence times and edge-to-attractor distances.
  6. Saves summaries and paper-facing resilience metrics for the synthesis figure.

Run from the project root:
    julia --project scripts/plasim_edge_analysis.jl

Edit the N_FILES_* constants below if the available edge-track files change.
"""

using DrWatson
@quickactivate "AMOCResilience"

include(srcdir("plasim_utils.jl"))

using DataFrames
using Statistics
using LinearAlgebra
using CSV

# ─────────────────────────────────────────────────────────────────────────────
# Configuration
# ─────────────────────────────────────────────────────────────────────────────

# Directory containing the generated PlaSim box-salinity NetCDF files.
const DATA_DIR = datadir("custom_readouts")

# The remaining paper-facing coordinates are deep-box salinities:
# salt_na   = North Atlantic, 35N-80N, 0-1000 m
# salt_trop = Tropical Atlantic, 35S-35N, 0-500 m
const VARIABLE_NAMES = ["salt_na", "salt_trop"]
const ON_IS_LOW = false   # AMOC-on has the higher North Atlantic box salinity

# AMOC strength (a physical, reduction-independent diagnostic) is stored in the
# compact sidecar produced by scripts/extract_amoc_strength.py.
const AMOC_STRENGTH_FILE = datadir("custom_readouts", "amoc_strength_timeseries.nc")

# CO2 level labels (used in filenames)
const CO2_LABEL_CURRENT  = "360ppm"
const CO2_LABEL_PREINDUSTRIAL = "285ppm"

# Number of NetCDF files per CO2 level (files that don't exist are skipped)
const N_FILES_360 = 38
const N_FILES_285 = 37

const N_DIMS = length(VARIABLE_NAMES)

# Convergence thresholds in the selected salinity-coordinate units.
const EPSILON_ON  = 0.1   # threshold for AMOC-on trajectories
const EPSILON_OFF = 0.2   # threshold for AMOC-off trajectories

# Fraction of trajectory end used to classify trajectories (not for attractor
# estimation — attractor positions come from the dedicated equilibrium files)
const FINAL_FRACTION = 0.1

# Number of standard deviations for ellipse-based metrics
const ELLIPSE_SIGMA = 4

# ─────────────────────────────────────────────────────────────────────────────
# File pattern helpers
# ─────────────────────────────────────────────────────────────────────────────

file_pattern_360(i) = "plasimelancholia_$(CO2_LABEL_CURRENT)_edgetrack_iter$(lpad(i-1, 3, '0')).etc.nc"
file_pattern_285(i) = "plasimelancholia_$(CO2_LABEL_PREINDUSTRIAL)_edgetrack_itx$(lpad(i-1, 3, '0')).etc.nc"

# ─────────────────────────────────────────────────────────────────────────────
# Load data
# ─────────────────────────────────────────────────────────────────────────────

@info "Loading 285 ppm trajectories..."
df_285 = load_plasim_trajectories(;
    co2_label      = CO2_LABEL_PREINDUSTRIAL,
    data_dir       = DATA_DIR,
    n_files        = N_FILES_285,
    variable_names = VARIABLE_NAMES,
    file_pattern   = file_pattern_285,
)

@info "Loading 360 ppm trajectories..."
df_360 = load_plasim_trajectories(;
    co2_label      = CO2_LABEL_CURRENT,
    data_dir       = DATA_DIR,
    n_files        = N_FILES_360,
    variable_names = VARIABLE_NAMES,
    file_pattern   = file_pattern_360,
)

# ─────────────────────────────────────────────────────────────────────────────
# Load converged equilibrium states (attractor & edge positions)
#
# These files contain trajectories that have already converged to the vicinity
# of the AMOC-on, AMOC-off, and edge (saddle) equilibria.  Their time-mean
# gives better attractor/edge-state estimates than the final states of the
# bisection trajectories.
# ─────────────────────────────────────────────────────────────────────────────

@info "Loading converged equilibrium states for 285 ppm..."
att_on_285  = load_plasim_state_mean(
    joinpath(DATA_DIR, "plasimelancholia_$(CO2_LABEL_PREINDUSTRIAL)_on.etc.nc"),
    VARIABLE_NAMES)
att_off_285 = load_plasim_state_mean(
    joinpath(DATA_DIR, "plasimelancholia_$(CO2_LABEL_PREINDUSTRIAL)_of.etc.nc"),
    VARIABLE_NAMES)
attractors_285 = Dict{Int, Vector{Float64}}(1 => att_on_285, 2 => att_off_285)
# edge_285 (mean) and edge_cov_285 are computed from the trimmed edge trajectory below.

# Full edge-state time series for the trimmed mean and covariance.
ts_ed_285  = load_plasim_state_timeseries(
    joinpath(DATA_DIR, "plasimelancholia_$(CO2_LABEL_PREINDUSTRIAL)_ed.etc.nc"),
    VARIABLE_NAMES)

@info "Loading converged equilibrium states for 360 ppm..."
att_on_360  = load_plasim_state_mean(
    joinpath(DATA_DIR, "plasimelancholia_$(CO2_LABEL_CURRENT)_on.etc.nc"),
    VARIABLE_NAMES)
att_off_360 = load_plasim_state_mean(
    joinpath(DATA_DIR, "plasimelancholia_$(CO2_LABEL_CURRENT)_of.etc.nc"),
    VARIABLE_NAMES)
attractors_360 = Dict{Int, Vector{Float64}}(1 => att_on_360, 2 => att_off_360)
# edge_360 (mean) and edge_cov_360 are computed from the trimmed edge trajectory below.

# Full edge-state time series for the trimmed mean and covariance.
ts_ed_360  = load_plasim_state_timeseries(
    joinpath(DATA_DIR, "plasimelancholia_$(CO2_LABEL_CURRENT)_ed.etc.nc"),
    VARIABLE_NAMES)

# ─────────────────────────────────────────────────────────────────────────────
# Trim the start of the edge (saddle) equilibrium trajectories.
# Applied here in the analysis (NOT in the data preprocessing): the first years
# of each edge run are a transient before the trajectory settles on the saddle,
# so they are dropped before the edge mean / covariance / ellipse are computed.
# ─────────────────────────────────────────────────────────────────────────────
const EDGE_CUT = Dict(CO2_LABEL_PREINDUSTRIAL => 4, CO2_LABEL_CURRENT => 60)  # years
ts_ed_285 = ts_ed_285[(EDGE_CUT[CO2_LABEL_PREINDUSTRIAL] + 1):end, :]
ts_ed_360 = ts_ed_360[(EDGE_CUT[CO2_LABEL_CURRENT] + 1):end, :]
@info "Edge equilibrium starts trimmed: 285 ppm -$(EDGE_CUT[CO2_LABEL_PREINDUSTRIAL]) yr, 360 ppm -$(EDGE_CUT[CO2_LABEL_CURRENT]) yr"

# Edge-state mean and covariance from the trimmed edge trajectories (NaN rows dropped).
function _edge_mean_cov(ts::Matrix)
    valid = [!any(isnan, ts[t, :]) for t in axes(ts, 1)]
    d = ts[valid, :]
    return vec(mean(d, dims = 1)), cov(d)
end
edge_285, edge_cov_285 = _edge_mean_cov(ts_ed_285)
edge_360, edge_cov_360 = _edge_mean_cov(ts_ed_360)

# ─────────────────────────────────────────────────────────────────────────────
# Local variability (covariance matrices needed for ellipse-based metrics)
# ─────────────────────────────────────────────────────────────────────────────

@info "Computing local variability for 285 ppm..."
var_on_285  = compute_local_variability(
    joinpath(DATA_DIR, "plasimelancholia_$(CO2_LABEL_PREINDUSTRIAL)_on.etc.nc"), VARIABLE_NAMES)
var_off_285 = compute_local_variability(
    joinpath(DATA_DIR, "plasimelancholia_$(CO2_LABEL_PREINDUSTRIAL)_of.etc.nc"), VARIABLE_NAMES)

@info "Computing local variability for 360 ppm..."
var_on_360  = compute_local_variability(
    joinpath(DATA_DIR, "plasimelancholia_$(CO2_LABEL_CURRENT)_on.etc.nc"), VARIABLE_NAMES)
var_off_360 = compute_local_variability(
    joinpath(DATA_DIR, "plasimelancholia_$(CO2_LABEL_CURRENT)_of.etc.nc"), VARIABLE_NAMES)

# ─────────────────────────────────────────────────────────────────────────────
# Run resilience summary for both CO2 levels
# ─────────────────────────────────────────────────────────────────────────────

@info "Computing resilience summary for 285 ppm..."
summary_285 = plasim_resilience_summary(df_285, N_DIMS;
    final_fraction = FINAL_FRACTION,
    ε_on           = EPSILON_ON,
    ε_off          = EPSILON_OFF,
    attractors     = attractors_285,
    edge_state     = edge_285,
    cov_on         = var_on_285.covariance,
    cov_off        = var_off_285.covariance,
    edge_cov       = edge_cov_285,
    sigma          = ELLIPSE_SIGMA,
    check_dims     = 2,
    on_is_low      = ON_IS_LOW,
)

@info "Computing resilience summary for 360 ppm..."
summary_360 = plasim_resilience_summary(df_360, N_DIMS;
    final_fraction = FINAL_FRACTION,
    ε_on           = EPSILON_ON,
    ε_off          = EPSILON_OFF,
    attractors     = attractors_360,
    edge_state     = edge_360,
    cov_on         = var_on_360.covariance,
    cov_off        = var_off_360.covariance,
    edge_cov       = edge_cov_360,
    sigma          = ELLIPSE_SIGMA,
    check_dims     = 2,
    on_is_low      = ON_IS_LOW,
)

# ─────────────────────────────────────────────────────────────────────────────
# Print summary statistics
# ─────────────────────────────────────────────────────────────────────────────

println("\n=== PlaSim Edge State Analysis ===\n")

for (label, s) in [("285 ppm", summary_285), ("360 ppm", summary_360)]
    println("--- $label ---")
    println("  Trajectories AMOC-on  : $(s.n_on)  (converged: $(s.n_converged_on))")
    println("  Trajectories AMOC-off : $(s.n_off)  (converged: $(s.n_converged_off))")
    println("  Mean convergence time  (AMOC-on ) : $(round(s.mean_conv_time_on;  digits=1)) yr  [converged only]")
    println("  Mean convergence time  (AMOC-off) : $(round(s.mean_conv_time_off; digits=1)) yr  [converged only]")
    println("  Mean edge→attractor dist (on ) : $(round(s.mean_dist_on;  digits=4))")
    println("  Mean edge→attractor dist (off) : $(round(s.mean_dist_off; digits=4))")
    println()
end

# ─────────────────────────────────────────────────────────────────────────────
# Save processed results
# ─────────────────────────────────────────────────────────────────────────────

results_to_save = Dict(
    "summary_360" => summary_360,
    "summary_285" => summary_285,
)

wsave(datadir("results", "resilience_summaries.jld2"), results_to_save)
@info "Results saved to: $(datadir("results", "resilience_summaries.jld2"))"

# ─────────────────────────────────────────────────────────────────────────────
# Save key metrics to CSV
# ─────────────────────────────────────────────────────────────────────────────

# Size of the 1σ Gaussian ellipse in the selected salinity-coordinate plane.
function ellipsoid_volume(C::Matrix)
    return π * sqrt(det(Symmetric(C)))
end

# Mean AMOC strength from the standalone sidecar file.
function mean_amoc_strength(source_filename::String)
    data = load_amoc_strength_series(AMOC_STRENGTH_FILE, source_filename)
    data === nothing && return NaN
    valid = filter(!isnan, data)
    isempty(valid) ? NaN : mean(valid)
end

amoc_on_285  = mean_amoc_strength("plasimelancholia_$(CO2_LABEL_PREINDUSTRIAL)_on.etc.nc")
amoc_off_285 = mean_amoc_strength("plasimelancholia_$(CO2_LABEL_PREINDUSTRIAL)_of.etc.nc")
amoc_on_360  = mean_amoc_strength("plasimelancholia_$(CO2_LABEL_CURRENT)_on.etc.nc")
amoc_off_360 = mean_amoc_strength("plasimelancholia_$(CO2_LABEL_CURRENT)_of.etc.nc")

ellipse_long_axis_1sigma(C::Matrix) = 2000 * sqrt(maximum(eigvals(Symmetric(C[1:2, 1:2]))))

# local_resilience = 1 / ellipse_long_axis_1sigma = 1 / (2000 × √λ_max(C[1:2,1:2]))
local_resilience_ellipse(C::Matrix) = 1.0 / ellipse_long_axis_1sigma(C)

metrics_df = DataFrame(
    co2_ppm            = [285,                        285,                         360,                        360                        ],
    state              = ["AMOC-on",                  "AMOC-off",                  "AMOC-on",                  "AMOC-off"                 ],
    mean_conv_time_yr  = [summary_285.mean_conv_time_on,  summary_285.mean_conv_time_off,  summary_360.mean_conv_time_on,  summary_360.mean_conv_time_off ],
    mean_edge_dist     = [summary_285.mean_dist_on,       summary_285.mean_dist_off,       summary_360.mean_dist_on,       summary_360.mean_dist_off      ],
    ellipsoid_volume_1sigma = [
        ellipsoid_volume(var_on_285.covariance),
        ellipsoid_volume(var_off_285.covariance),
        ellipsoid_volume(var_on_360.covariance),
        ellipsoid_volume(var_off_360.covariance),
    ],
    ellipse_long_axis_1sigma = [
        ellipse_long_axis_1sigma(var_on_285.covariance),
        ellipse_long_axis_1sigma(var_off_285.covariance),
        ellipse_long_axis_1sigma(var_on_360.covariance),
        ellipse_long_axis_1sigma(var_off_360.covariance),
    ],
    local_resilience = [
        local_resilience_ellipse(var_on_285.covariance),
        local_resilience_ellipse(var_off_285.covariance),
        local_resilience_ellipse(var_on_360.covariance),
        local_resilience_ellipse(var_off_360.covariance),
    ],
    mean_amoc_strength_Sv = [amoc_on_285, amoc_off_285, amoc_on_360, amoc_off_360],
)

csv_path = datadir("results", "resilience_metrics.csv")
CSV.write(csv_path, metrics_df)
@info "Metrics CSV saved to: $csv_path"

# ─────────────────────────────────────────────────────────────────────────────
# Local variability summary print
# ─────────────────────────────────────────────────────────────────────────────

# Print summary
println("\n=== Local Variability around Equilibria ===\n")
for (lbl, von, voff) in [
    ("285 ppm", var_on_285, var_off_285),
    ("360 ppm", var_on_360, var_off_360),
]
    println("--- $lbl ---")
    for (state, v) in [("AMOC-on", von), ("AMOC-off", voff)]
        println("  $state (n=$(v.n_samples) yr):")
        println("    Std per dim        : $(round.(v.std_per_dim;    digits=4))")
        println("    Total variance     : $(round(v.total_variance;  digits=6))")
        println("    Dominant variance  : $(round(v.dominant_variance; digits=6))")
        println("    Mean dist from μ   : $(round(v.mean_dist;       digits=4))")
        println("    Lag-1 autocorr     : $(round.(v.lag1_autocorr;  digits=3))")
        println("    Autocorr time (yr) : $(round.(v.ac_times;       digits=1))")
    end
    println()
end
