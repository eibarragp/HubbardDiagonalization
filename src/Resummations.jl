"Defines resummation techniques for series acceleration."
module Resummations

export build_weighted_terms, bare_nlce, resummation_euler, resummation_wynn, resummation_shanks

"""
    build_weighted_terms(max_order::Int, coefficients::AbstractMatrix, data::Vector{Matrix{Float64}})

Constructs a series of weighted terms from the diagonalization results.

max_order: The maximum order of the series to construct.
coefficients: A matrix of coefficients for each order and term. Should have dimensions (num_terms, max_order).
data: A vector of T-u matrices from each cluster, in the same order as the coefficients.
Returns a vector of matrices, where each matrix corresponds to a weighted term in the series.
"""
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

"""
    bare_nlce(data::Vector{Matrix{Float64}}) -> Vector{Matrix{Float64}}

Computes the bare NLCE series by summing the terms returned by build_weighted_terms.
"""
bare_nlce(data::Vector{Matrix{Float64}}) = cumsum(data)

"""
    resummation_euler(data::Vector{Matrix{Float64}}) -> Vector{Matrix{Float64}}

Applies Euler resummation to a series of terms. Note that unlike the other resummation methods,
this method should be fed the original terms (from build_weighted_terms) rather than the partial sums
(from bare_nlce).
"""
function resummation_euler(data::Vector{Matrix{Float64}})  # Takes original terms
    resummed_data = Vector{Matrix{Float64}}(undef, length(data))

    n_term = ones(Int, size(data[1]))
    workspace = Vector{Matrix{Float64}}(undef, length(data))

    for i in eachindex(workspace)
        workspace[i] = zeros(Float64, size(data[1]))
    end

    # TODO: It may be more efficient to perform this computation on one element at a time
    # rather than vectorizing. Someone should investigate.
    for j_term in 1:length(data)
        resummed_data[j_term] = wijngaarden_step!(
            j_term > 1 ? resummed_data[j_term-1] : zeros(Float64, size(data[1])),
            data[j_term],
            j_term,
            n_term,
            workspace,
        )
    end

    return resummed_data
end

"""
    wijngaarden_step!(sum::Matrix{Float64}, term::Matrix{Float64}, j_term::Int, n_term::Matrix{Int}, workspace::Vector{Matrix{Float64}})

Performs a single step of the Wijngaarden transformation as part of the Euler resummation.
This algorithm is based on the C implementation in Numerical Recipes.

sum: The cumulative sum of the series up to the previous term.
term: The current term to be added to the series.
j_term: The index of the current term in the series. Should be set to 1 for the first term.
n_term: Used internally.
    This should be initialized to a matrix of ones with the same size as `term` for the first call.
    The same matrix should be passed to subsequent calls to maintain state across terms.
workspace: A vector of matrices used for intermediate calculations.
    This should be preallocated to a vector with length equal to the maximum number of terms in the series,
    where each element is a matrix of the same size as `term`.
Returns the new cumulative sum of the series after adding the current term.
"""
function wijngaarden_step!(
    sum::Matrix{Float64},
    term::Matrix{Float64},
    j_term::Int,
    n_term::Matrix{Int},
    workspace::Vector{Matrix{Float64}},
)
    if j_term == 1
        workspace[1] = term
        return 0.5 * term
    end

    tmp = workspace[1]
    workspace[1] = term
    for j in 1:(maximum(n_term)-1)
        dum = workspace[j+1]
        should_update = j .< n_term
        workspace[j+1] = ifelse.(should_update, 0.5 * (workspace[j] + tmp), dum)
        tmp = ifelse.(should_update, dum, tmp)
    end

    new_sum = similar(sum)
    for i in eachindex(n_term)
        workspace[n_term[i]+1][i] = 0.5 * (workspace[n_term[i]][i] + tmp[i])
        should_increment = abs(workspace[n_term[i]+1][i]) <= abs(workspace[n_term[i]][i])
        if should_increment
            new_sum[i] = sum[i] + 0.5 * workspace[n_term[i]+1][i]
            n_term[i] = n_term[i] + 1
        else
            new_sum[i] = sum[i] + workspace[n_term[i]+1][i]
        end
    end
    return new_sum
end

"""
    resummation_wynn(data::Vector{Matrix{Float64}}) -> Vector{Matrix{Float64}}

Applies Wynn's resummation algorithm to a series of partial sums.

data: A vector of matrices representing the partial sums of the series. This should be the output of bare_nlce.

Returns a vector of matrices representing the most-converged value after each round of the algorithm.
"""
function resummation_wynn(data::Vector{Matrix{Float64}})
    previous_previous_sums = Vector{Matrix{Float64}}(undef, length(data)+1)
    fill!(previous_previous_sums, zeros(Float64, size(data[1])))  # Not unique objects (but it doesn't matter here)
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

"""
    wynn_step(previous_previous_sums::Vector{Matrix{Float64}}, previous_sums::Vector{Matrix{Float64}}) -> Vector{Matrix{Float64}}

Performs a single step of Wynn's resummation algorithm.
previous_previous_sums: A vector of matrices representing the partial sums from two iterations ago.
previous_sums: A vector of matrices representing the partial sums from the previous iteration.

Returns a vector of matrices representing the new partial sums after applying Wynn's algorithm.
"""
function wynn_step(
    previous_previous_sums::Vector{Matrix{Float64}},
    previous_sums::Vector{Matrix{Float64}},
)
    deltas = diff(previous_sums)

    relevant_old_sums = @view previous_previous_sums[2:(end-1)]

    reciprocal_deltas = map(delta -> 1 ./ delta, deltas)
    return relevant_old_sums .+ reciprocal_deltas
end

"""
    resummation_shanks(data::Vector{Matrix{Float64}}) -> Vector{Matrix{Float64}}

Applies Shanks transformation to a series of partial sums.

data: A vector of matrices representing the partial sums of the series. This should be the output of bare_nlce.

Returns a vector of matrices representing the most-converged value after each round of the algorithm.
"""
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

"""
    shanks_transformation(data::Vector{Matrix{Float64}}) -> Vector{Matrix{Float64}}

Applies a single Shanks transformation to a series of partial sums.

data: A vector of matrices representing the partial sums of the series.

Returns a vector of matrices representing the new series after applying the Shanks transformation.
"""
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
