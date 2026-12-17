module GaussDCA

export gDCA, printrank

using LinearAlgebra, Printf
using DCAUtils

"""
    gDCA(filname::AbstractString; kwargs...)

Reads a (possibly gzipped) FASTA file, and returns a predicted contact ranking,
in the form of a Vector of triples, each triple containing two indices `i` and
`j` (with `i` < `j`) and a score. The indices start counting from 1, and denote
pair of residue positions in the given alignment; pairs which are separated by
less than a given number of residues (by default 5) are filtered out. The
triples are sorted by score in descending order, such that predicted contacts
should come up on top.

Keyword arguments:

* `pseudocount`: the value of the pseudo-count parameter, between `0` and `1`.
  the default is `0.8`, which gives good results when the Frobenius norm score
  is used (see below); a good value for the Direct Information score is `0.2`.

* `θ`: the value of the similarity threshold. By default it is `:auto`, which
  means it will be automatically computed (this takes additional time);
  otherwise, a real value between `0` and `1` can be given.

* `score`: the scoring function to use. There are two possibilities, `:DI` for
  the Direct Information, and `:frob` for the Frobenius norm. The default is
  `:frob`. (Note the leading colon: this argument is passed as a symbol).

* `min_separation`: the minimum separation between residues in the output
  ranking. Must be ≥ `1`. The default is `5`.

* `max_gap_fraction`: maximum fraction of gap symbols in a sequence; sequences
  that exceed this threshold are discarded. The default value is `0.9`.

* `remove_dups`: remove duplicate sequences.
"""
function gDCA(filename::AbstractString;
        max_gap_fraction::Real = 0.9,
        remove_dups::Bool = false,
        kwargs...)
    check_arguments(filename, max_gap_fraction)

    Z = read_fasta_alignment(filename, max_gap_fraction)
    if remove_dups
        Z, _ = remove_duplicate_sequences(Z)
    end

    return gDCA(Z; kwargs...)
end

"""
    gDCA(Z::Matrix{Int8}; kwargs...)

Same as gDCA(::AbstractString; kwargs...) but it takes as argument a matrix
alignment already parsed (of size N×M where N=#sequences and M=#residues;
entries in 1..q).

The keyword arguments are the same as for the file version, except that
`max_gap_fraction` and `remove_dups` are not available.
"""
function gDCA(
        Z::Matrix{Int8};
        pseudocount::Real = 0.8,
        θ = :auto,
        score::Symbol = :frob,
        min_separation::Integer = 5,
    )

    check_arguments(pseudocount, θ, score, min_separation)

    N, M = size(Z)
    q = Int(maximum(Z))
    q ≥ 32 && error("parameter q=$q is too big (max 31 is allowed)")

    Pi_true, Pij_true, Meff, _ = compute_weighted_frequencies(Z, q, θ)

    Pi, Pij = add_pseudocount(Pi_true, Pij_true, Float64(pseudocount), q)

    C = compute_C(Pi, Pij)

    mJ = inv(cholesky(C))

    if score == :DI
        S = compute_DI_gauss(mJ, C, q)
    else
        S = compute_FN(mJ, q)
    end

    S = correct_APC(S)

    R = compute_ranking(S, min_separation)

    return R
end

function check_arguments(filename::AbstractString, pseudocount::Real, θ, max_gap_fraction, score, min_separation)
    check_arguments(filename, max_gap_fraction) || return false
    return check_arguments(pseudocount, θ, score, min_separation)
end

# parsing arguments
function check_arguments(filename::AbstractString, max_gap_fraction::Real)
    aerror(s) = throw(ArgumentError(s))
    0 <= max_gap_fraction <= 1 ||
        aerror("invalid max_gap_fraction value: $max_gap_fraction (must be between 0 and 1)")
    isfile(filename) ||
        aerror("cannot open file $filename")

    return true
end

# computational arguments
function check_arguments(pseudocount::Real, θ, score, min_separation)
    aerror(s) = throw(ArgumentError(s))
    0 <= pseudocount <= 1 ||
        aerror("invalid pseudocount value: $pseudocount (must be between 0 and 1)")
    θ == :auto || (θ isa Real && 0 <= θ <= 1) ||
        aerror("invalid θ value: $θ (must be either :auto, or a number between 0 and 1)")
    score in [:DI, :frob] ||
        aerror("invalid score value: $score (must be either :DI or :frob)")
    min_separation >= 1 ||
        aerror("invalid min_separation value: $min_separation (must be >= 1)")

    return true
end

"""
    printrank(output = STDOUT, R)

Helper function to print out the returned value of [`gDCA`](@ref). `output` can be
a filename or an `IO` stream; if omitted, the standard terminal output will be used.
"""
function printrank end

function printrank(io::IO, R::Vector{Tuple{Int,Int,Float64}})
    for I in R
        @printf(io, "%i %i %e\n", I[1], I[2], I[3])
    end
end
printrank(R::Vector{Tuple{Int,Int,Float64}}) = printrank(STDOUT, R)

printrank(outfile::AbstractString, R::Vector{Tuple{Int,Int,Float64}}) = open(f->printrank(f, R), outfile, "w")

compute_C(Pi::Vector{Float64}, Pij::Matrix{Float64}) = Pij - Pi * Pi'

function correct_APC(S::Matrix)
    N = size(S, 1)
    Si = sum(S, dims=1)
    Sj = sum(S, dims=2)
    Sa = sum(S) * (1 - 1/N)

    S -= (Sj * Si) / Sa
    return S
end

function compute_ranking(S::Matrix{Float64}, min_separation::Int = 5)
    N = size(S, 1)
    R = Array{Tuple{Int,Int,Float64}}(undef, ((N-min_separation)*(N-min_separation+1)) ÷ 2)
    counter = 0
    for i = 1:N-min_separation, j = i+min_separation:N
        counter += 1
        R[counter] = (i, j, S[j,i])
    end

    sort!(R, by=x->x[3], rev=true)
    return R
end

end # module
