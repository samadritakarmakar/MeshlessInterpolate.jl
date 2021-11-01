#include("rbf.jl")

function loocv(coordArray::AbstractArray{Float64}, specimen::AbstractArray{Float64}, rbFunction::Function, start_ϵ::Float64, end_ϵ::Float64, noOfTrials::Int64)
    #M = generateRbfMatrix(coordArray, specimen, rbFunction, rbfParameters)
    if (size(coordArray, 2) == 1)
        coordArray = coordArray'
    end
    ϵ_s = collect(LinRange(start_ϵ ,end_ϵ ,noOfTrials))
    errMax = zero(ϵ_s)
    counter = 1
    for ϵ ∈ ϵ_s
        M = generateRbfMatrix(coordArray, specimen, rbFunction, (ϵ,))
        invM = inv(M)
        err = invM*specimen./diag(invM)
        errMax[counter] = norm(err,Inf)
        counter += 1
    end
    #println("errMax = $errMax")
    return ϵ_s[argmin(errMax)]
end