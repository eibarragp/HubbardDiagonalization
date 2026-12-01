module Resummations

function build_weighted_terms(
    max_order::Int,
    coefficients::AbstractMatrix,
    data::Vector{Matrix{Float64}},
)
    terms = Vector{Matrix{Float64}}(undef, max_order)
    for order in 1:max_order
        terms[order] = sum(coefficients[:, order] .* data)
    end
    return terms
end

bare_nlce(data::Vector{Matrix{Float64}}) = cumsum(data)

function resummation_euler(data::Vector{Matrix{Float64}})  # Takes original terms
    resummed_data = Vector{Matrix{Float64}}(undef, length(data))

    n_term = ones(Int, size(data[1]))
    workspace = Vector{Matrix{Float64}}(undef, length(data))

    for i in eachindex(workspace)
        workspace[i] = zeros(Float64, size(data[1]))
    end

    for j_term in 1:length(data)
        n_term, resummed_data[j_term] = wijngaarden_step(
            j_term > 1 ? resummed_data[j_term-1] : zeros(Float64, size(data[1])),
            data[j_term],
            n_term,
            j_term,
            workspace,
        )
    end

    return resummed_data
end

function wijngaarden_step(
    sum::Matrix{Float64},
    term::Matrix{Float64},
    n_term::Matrix{Int},
    j_term::Int,
    workspace::Vector{Matrix{Float64}},
)
    if j_term == 1
        workspace[1] = term
        return n_term, 0.5 * term
    end

    tmp = workspace[1]
    workspace[1] = term
    for j in 1:(maximum(n_term)-1)
        dum = workspace[j+1]
        should_update = j .< n_term
        workspace[j+1] = ifelse.(should_update, 0.5 * (workspace[j] + tmp), dum)
        tmp = ifelse.(should_update, dum, tmp)
    end

    new_ns = similar(n_term)
    new_sum = similar(sum)
    for i in eachindex(n_term)
        workspace[n_term[i]+1][i] = 0.5 * (workspace[n_term[i]][i] + tmp[i])
        should_increment = abs(workspace[n_term[i]+1][i]) <= abs(workspace[n_term[i]][i])
        new_ns[i] = should_increment ? n_term[i] + 1 : n_term[i]
        new_sum[i] = sum[i] + (should_increment ? 0.5 : 1) * workspace[n_term[i]+1][i]
    end
    return new_ns, new_sum
end

function resummation_wynn(data::Vector{Matrix{Float64}})  # Takes partial sums
    previous_previous_sums = Vector{Matrix{Float64}}(undef, length(data)+1)
    fill!(previous_previous_sums, zeros(Float64, size(data[1])))  # Not unique objects
    previous_sums = data

    num_cycles = length(data) - 1
    if isodd(num_cycles)
        num_cycles -= 1
    end

    resummed_data = Vector{Matrix{Float64}}(undef, num_cycles ÷ 2)

    for cycle in 1:num_cycles
        previous_previous_sums, previous_sums =
            previous_sums, wynn_step(previous_previous_sums, previous_sums)

        # Odd rounds diverge
        if iseven(cycle)
            resummed_data[cycle÷2] = previous_sums[end]
        end
    end
    return resummed_data
end

function wynn_step(
    previous_previous_sums::Vector{Matrix{Float64}},
    previous_sums::Vector{Matrix{Float64}},
)
    deltas = diff(previous_sums)

    relevant_old_sums = @view previous_previous_sums[2:(end-1)]

    reciprocal_deltas = map(delta -> 1 ./ delta, deltas)
    return relevant_old_sums .+ reciprocal_deltas
end

function resummation_shanks(data::Vector{Matrix{Float64}})  # Takes partial sums
    num_cycles = (length(data) - 1) ÷ 2

    resummed_data = Vector{Matrix{Float64}}(undef, num_cycles)

    previous_series = data

    for j_term in 1:num_cycles
        previous_series = shanks_transformation(previous_series)
        resummed_data[j_term] = previous_series[end]
    end

    return resummed_data
end

function shanks_transformation(data::Vector{Matrix{Float64}})
    n_transformed_terms = length(data) - 2
    transformed_data = Vector{Matrix{Float64}}(undef, n_transformed_terms)

    deltas = diff(data)
    delta2s = diff(deltas)

    for term in 1:n_transformed_terms
        transformed_data[term] = @. data[term+2] - (deltas[term+1])^2 / delta2s[term]
    end

    return transformed_data
end

end # module Resummations
