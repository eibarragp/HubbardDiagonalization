module DataHelpers

import ..CSVUtil
import ..ExactDiagonalization as ED
import ..Resummations
import ..Utils

import CSV
import JSON3 as JSON
import Logging
import TOML

# Set up plotting backend
using Plots
const use_unicode_plots = false
if use_unicode_plots
    import UnicodePlots
    unicodeplots()
end

"""
    export_observable_data(
        T_vals::AbstractVector{Float64},
        u_vals::AbstractVector{Float64},
        observable_data::Dict{String,Matrix{Float64}},
        config::ED.TestConfiguration,
        output_dir::String,
    )

Exports the computed observable data to CSV files.
"""
function export_observable_data(
    T_vals::AbstractVector{Float64},
    u_vals::AbstractVector{Float64},
    observable_data::Dict{String,Matrix{Float64}},
    config::ED.TestConfiguration,
    output_dir::String,
)
    @info "Exporting observable data..."

    # Save each observable to a CSV file
    for (observable_name, data_matrix) in observable_data
        labeled_matrix = hcat(["u/T", T_vals...], vcat(u_vals', data_matrix))
        CSV.write(
            "$(output_dir)/$(observable_name).csv",
            CSV.Tables.table(labeled_matrix),
            writeheader = false,
        )
    end
    # Save the parameters to a TOML file for easy loading later
    open("$(output_dir)/RunInfo.toml", "w") do run_info_file
        TOML.print(
            run_info_file,
            Dict(
                "parameters" => Dict(
                    "num_colors" => config.num_colors,
                    "t" => config.t,
                    "u_test" => config.u_test,
                    "U" => config.U,
                ),
            ),
        )
    end
end

"""
    merge_results_with_nlce(cluster_file::String, data_dirs::Vector{String}, observables::Vector{String}, nlce_orders::Vector{Int}) -> Dict{String,Matrix{Float64}}

Merges the results from different clusters using NLCE
cluster_file: The path to the cluster file containing the cluster definitions and their coefficients
data_dirs: A vector of paths to the directories containing the computed data for each cluster.
            The order of the directories should match the order returned by sorted_clusters(cluster_data).
observables: A vector of the names of the observables to merge
nlce_orders: A vector of the NLCE orders to compute (e.g. [1, 2, 3] to compute up to 3rd order)
validate_mode: A string indicating how to validate the input data before processing. (See validate_datasets())

Returns a dictionary mapping observable names (with NLCE order appended) to their merged data matrices.
"""
function merge_results_with_nlce(
    cluster_file::String,
    data_dirs::Vector{String},
    observables::Vector{String},
    nlce_orders::Vector{Int},
    validate_mode::String,
)
    if validate_mode != "no"
        validate_datasets(data_dirs, validate_mode == "scan_only", true)  # TODO: Perform additional checks!
        @info "Input data validated!"
    else
        @warn "Skipping validation of input data, per user request."
    end

    # Extract the coefficients
    cluster_data = JSON.read(read(cluster_file, String))

    max_order = maximum(nlce_orders)

    coefficients = []
    for cluster in sorted_clusters(cluster_data)
        if length(cluster[1]) <= max_order
            push!(coefficients, cluster[3])
        end
    end

    if length(data_dirs) != length(coefficients)
        error(
            "Number of provided clusters ($(length(data_dirs))) does not match the required number ($(length(coefficients)) to perform NLCE to order $max_order!",
        )
    end

    # Convert coefficients into a useful form: [Cluster Index, NLCE Order]
    coefficients = hcat(coefficients...)'

    @info "Coefficients loaded for $(length(data_dirs)) clusters"
    @debug "Coefficients: $coefficients"

    @info "Loading ED data for each cluster..."

    # Load the data for each cluster and store it in a dictionary of the form Dict{ObservableName => [ClusterIndex => DataMatrix]}
    cluster_observable_data = Dict{String,Vector{Matrix{Float64}}}()
    for observable in observables
        cluster_data = Vector{Matrix{Float64}}()
        for data_dir in data_dirs
            data_path = "$(data_dir)/$(observable).csv"
            data_matrix = CSVUtil.load_csv_matrix(data_path)[2:end, 2:end]  # Skip the first row and column, which contain the u and T values (we'll assume these are the same as in SimulationConfig.toml)
            push!(cluster_data, data_matrix)
        end

        cluster_observable_data[observable] = cluster_data
    end

    @info "Data loaded for $(length(data_dirs)) clusters and $(length(observables)) observables."

    # Compute the NLCE results!
    observable_data = Dict{String,Matrix{Float64}}()

    """
        add_results_for_resummation(observable::String, resummation_method::String, results::Vector{Matrix{Float64}})

    A convenience function to add the results of a resummation method to the observable_data dictionary with a consistent naming scheme.
    observable: The name of the observable
    resummation_method: The name of the resummation method
    results: The results of the resummation method
    """
    function add_results_for_resummation(
        observable::String,
        resummation_method::String,
        results::Vector{Matrix{Float64}},
    )
        for (order, result) in enumerate(results)
            observable_data["$(observable)_$(resummation_method)_Order_$order"] = result
        end
    end

    # For each observable,
    for observable in observables
        # Compute the weighted terms for the NLCE series
        terms = Resummations.build_weighted_terms(
            max_order,
            coefficients,
            cluster_observable_data[observable],
        )

        # Compute the NLCE series and the resummations
        nlce_series = Resummations.bare_nlce(terms)
        add_results_for_resummation(observable, "NLCE", nlce_series)
        add_results_for_resummation(
            observable,
            "Euler",
            Resummations.resummation_euler(terms),
        )
        add_results_for_resummation(
            observable,
            "Wynn",
            Resummations.resummation_wynn(nlce_series),
        )
        add_results_for_resummation(
            observable,
            "Shanks",
            Resummations.resummation_shanks(nlce_series),
        )
    end

    return observable_data
end

"""
    sorted_clusters(cluster_data::AbstractDict) -> Vector{Tuple}

Sorts the clusters from the cluster data dictionary first by order and then by id (both cases ascending)
Returns a vector of tuples of whatever form is in the cluster file, but with the id appended as an Int128
"""
function sorted_clusters(cluster_data::AbstractDict)
    clusters = []

    # Load the clusters into a vector
    for (id, cluster) in cluster_data
        # Append the id so that we can sort by it to ensure a consistent order
        push!(clusters, (cluster..., parse(Int128, String(id))))  # The id is too large to be stored as an Int
    end

    # Sort and return the result
    return sort(clusters; lt = (a, b) -> begin
        # Sort primarily by size
        if length(a[1]) != length(b[1])
            return length(a[1]) < length(b[1])
        end
        # Then sort by id
        return a[4] < b[4]
    end)
end


function load_config_from_output_dir(datadir::String)
    config_path = joinpath(datadir, "RunInfo.toml")
    if !isfile(config_path)
        error("RunInfo.toml not found in $datadir")
    end
    params = get(TOML.parsefile(config_path), "parameters", nothing)
    if params === nothing
        error("No [parameters] section found in RunInfo.toml at $config_path")
    end
    config = ED.TestConfiguration(; Utils.convert_strings_to_symbols(params)...)
    return config
end

function validate_datasets(datadirs::Vector{String}, scan_only::Bool, enforce_same_U::Bool)
    test_config = load_config_from_output_dir(datadirs[1])
    Us = [test_config.U]

    for datadir in @view datadirs[2:end]
        config = load_config_from_output_dir(datadir)
        push!(Us, config.U)

        # We don't care about u_test.
        if !scan_only && (
            (config.t != test_config.t) ||
            (config.num_colors != test_config.num_colors) ||
            (config.U != test_config.U && enforce_same_U)
        )
            error("Test configuration mismatch between $datadir and $(datadirs[1]).")
        end
    end

    return test_config, Us
end

"""
    export_observable_data(
        plot_config::Dict{String,Any},
        T_vals::AbstractVector{Float64},
        u_vals::AbstractVector{Float64},
        observable_data::Dict{String,Matrix{Float64}},
        config::ED.TestConfiguration,
        num_sites_str::String,
        using_nlce::Bool,
        output_dir::String,
    )

Generates plots for the computed observables based on the provided plot configuration.
"""
function plot_observable_data(
    plot_config::Dict{String,Any},
    T_vals::AbstractVector{Float64},
    u_vals::AbstractVector{Float64},
    observable_data::Dict{String,Matrix{Float64}},
    config::ED.TestConfiguration,
    num_sites_str::String,
    using_nlce::Bool,
    output_dir::String,
)
    plot_width = plot_config["width"]
    plot_height = plot_config["height"]

    # Load csv (if requested)
    if haskey(plot_config, "overlay_data") &&
       lowercase(plot_config["overlay_data"]) != "none"
        csv_path = plot_config["overlay_data"]
        @info "Loading CSV overlay data from $csv_path..."
        csv_overlay_u_vals, csv_overlay_T_vals, csv_overlay_data =
            CSVUtil.load_overlay_data(csv_path)

        # Clip csv data to the range of our computed data
        u_indices =
            CSVUtil.get_clip_indices(csv_overlay_u_vals, minimum(u_vals), maximum(u_vals))
        T_indices =
            CSVUtil.get_clip_indices(csv_overlay_T_vals, minimum(T_vals), maximum(T_vals))

        csv_overlay_u_vals = csv_overlay_u_vals[u_indices]
        csv_overlay_T_vals = csv_overlay_T_vals[T_indices]
        for (key, value) in csv_overlay_data
            csv_overlay_data[key] = value[T_indices, u_indices]
        end
    end

    @info "Plotting observables..."

    """
        plot_data(fixed_value::Float64, fixed_value_type::Symbol)

    Creates plots for the given fixed value of either T or u.
    fixed_value: The value of either T or u that's fixed.
    fixed_value_type: Either :T or :u, indicating which variable is fixed.
    """
    function plot_data(fixed_value::Float64, fixed_value_type::Symbol)
        # Because we know which value is fixed, we can set up the axes accordingly
        if fixed_value_type == :T
            fixed_value_name = "T"  # Name of the fixed variable
            fixed_axis = T_vals     # Value array for the fixed variable (to get the index in the computed data)
            x_axis_name = "u"       # x-axis label
            x_axis = u_vals         # x-axis values for the generated data
            indexer = (index, data) -> data[index, :]  # Function to index into the data matrices
            if @isdefined(csv_overlay_data)
                fixed_overlay_axis = csv_overlay_T_vals  # Value array for the fixed variable (to get the index in the CSV data)
                x_overlay_axis = csv_overlay_u_vals  # x-axis values for the CSV data
            end
        elseif fixed_value_type == :u
            # Same as above, but altered for fixed u
            fixed_value_name = "u"
            fixed_axis = u_vals
            x_axis = T_vals
            x_axis_name = "T"
            indexer = (index, data) -> data[:, index]
            if @isdefined(csv_overlay_data)
                fixed_overlay_axis = csv_overlay_u_vals
                x_overlay_axis = csv_overlay_T_vals
            end
        else
            error("Invalid fixed_value_type: $fixed_value_type")
        end

        # Find the indices corresponding to the fixed value
        index = CSVUtil.find_index(fixed_axis, fixed_value, fixed_value_name)
        if index == -1
            @warn "Fixed value $fixed_value_name=$fixed_value not found in computed data; skipping plot."
            return
        end
        csv_index =
            @isdefined(csv_overlay_data) ?
            CSVUtil.find_index(fixed_overlay_axis, fixed_value, fixed_value_name) :
            # If no CSV data was loaded, just say we didn't find the axis
            -1

        # Array to store the subplots
        figures = []
        # For every subplot configuration
        for (observables, csv_overlays) in plot_config["observables"]
            # Create a plot
            figure = plot(
                xlabel = x_axis_name,
                ylabel = "Observable Value",
                title = join(observables, ", "),
                # Only show legend if it would be confusing without one
                legend_position = length(observables) > 1 || (
                    using_nlce ? true : length(csv_overlays) > 0 && csv_index != -1
                ),
                size = (plot_width, plot_height),
            )
            # Add each observable
            for observable_name in observables
                if using_nlce
                    for order in plot_config["nlce_orders"]
                        nlce_observable_name = "$(observable_name)_NLCE_Order_$order"
                        if length(observables) > 1
                            label = "$observable_name (Order $order)"
                        else
                            label = "Order $order"
                        end
                        plot!(
                            figure,
                            x_axis,
                            indexer(index, observable_data[nlce_observable_name]),
                            labels = label,
                        )
                    end
                else
                    if !haskey(observable_data, observable_name)
                        @warn "Observable $observable_name not found; skipping."
                        continue
                    end
                    plot!(
                        figure,
                        x_axis,
                        indexer(index, observable_data[observable_name]),
                        labels = observable_name,
                    )
                end
            end
            # If valid data exists in the CSV, add those observables too
            if csv_index != -1
                for csv_overlay_name in csv_overlays
                    if !haskey(csv_overlay_data, csv_overlay_name)
                        @warn "Overlay $csv_overlay_name not found; skipping."
                        continue
                    end
                    data = indexer(csv_index, csv_overlay_data[csv_overlay_name])
                    filtered_indices = 1:length(x_overlay_axis)
                    plot!(
                        figure,
                        x_overlay_axis[filtered_indices],
                        data[filtered_indices],
                        labels = "$(csv_overlay_name) (CSV Overlay)",
                        linestyle = :dash,
                    )
                end
            end

            # Add the subplot to the list
            push!(figures, figure)
        end

        # Merge all figures into a single plot
        combined_figure = plot(
            figures...;
            plot_title = "t=$(config.t), $fixed_value_name=$fixed_value, U=$(config.U), num_sites=$num_sites_str, num_colors=$(config.num_colors)",
            layout = length(figures),
        )

        # Save the plot
        savefig(
            combined_figure,
            "$(output_dir)/observable_data_$(fixed_value_name)_$fixed_value.png",
        )
    end

    # Create plots for each T value
    for T in plot_config["T_fixed_plots"]
        plot_data(Float64(T), :T)
    end

    # And create plots for each u value
    for u in plot_config["u_fixed_plots"]
        plot_data(Float64(u), :u)
    end

    return
end

# We need to flush the output stream in order to ensure that logs are written in a timely manner
# Yes, it's insane that we need to implement this ourselves.
# Modified from LoggingExtras.FileLogger
struct FlushingLogger <: Logging.AbstractLogger
    logger::Logging.ConsoleLogger
    stream::IO
end

FlushingLogger(stream::IO, args...; kwargs...) =
    FlushingLogger(Logging.ConsoleLogger(stream, args...; kwargs...), stream)
Logging.shouldlog(logger::FlushingLogger, args...) =
    Logging.shouldlog(logger.logger, args...)
Logging.min_enabled_level(logger::FlushingLogger) = Logging.min_enabled_level(logger.logger)
Logging.catch_exceptions(logger::FlushingLogger) = Logging.catch_exceptions(logger.logger)

function Logging.handle_message(logger::FlushingLogger, level, args...; kwargs...)
    Logging.handle_message(logger.logger, level, args...; kwargs...)

    # Only flush Info and above messages to avoid excessive flushing for debug messages
    # Info messages should be rare enough that this won't cause major performance issues.
    if level >= Logging.Info
        flush(logger.stream)
    end
end

end
