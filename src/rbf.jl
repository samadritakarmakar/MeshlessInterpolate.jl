#using LinearAlgebra
#include("polynomial.jl")
mutable struct Rbf
    refPositions::Array{Float64}
    rbFunction::Function
    rbfParameters::Tuple
    polynomialOrder::Int64
    specimenLength::Int64
    w::Array{Float64}
end

struct Loocv
    start_ϵ::Float64
    end_ϵ::Float64
    noOfTrials::Int64
end

function createSpecimen(datatype::Type, defaultLength = 3)
    if datatype == Float64
        return zeros(0)
    elseif (datatype <: AbstractArray{Float64, 1})
        return zeros(0, defaultLength)
    elseif (datatype <: AbstractArray{Float64, 2})
        return zeros(0, defaultLength != 3 ? defaultLength : 9)
    elseif (datatype <: AbstractArray{Float64, 4})
        return zeros(0, defaultLength != 3 ? defaultLength : 81)
    else
        return error("Unsupported Specimen Data-type: $datatype")
    end
end

function addSpecimen(specimen::Array{Float64}, data::Float64)
    return [specimen..., data]
end

function addSpecimen(specimen::Array{Float64}, data::AbstractArray{Float64})
    return vcat(specimen, (data[1:end])')
end

function gaussian(r::T, parameter::Tuple{Float64}=(1.0,)) where T
    ϵ, =  parameter
    return exp(-(ϵ*r)^2)
end

function multiQuadratic(r::T, parameter::Tuple{Float64}=(1.0,)) where T
    ϵ, =  parameter
    return sqrt(1+(ϵ*r)^2)
end

function multiQuadratic2(r::T, parameter::Tuple{Float64}=(1.0,)) where T
    ϵ, =  parameter
    return sqrt(ϵ+(r)^2)
end

function inverseQuadratic(r::T, parameter::Tuple{Float64}=(1.0,)) where T
    ϵ, =  parameter
    return 1.0/(1+(ϵ*r)^2)
end

function inverseMultiQuadratic(r::T, parameter::Tuple{Float64}=(1.0,)) where T
    ϵ, =  parameter
    return 1.0/sqrt(1+(ϵ*r)^2)
end

function wendland_1_0(distance::T, cutOffRadius::Tuple{Float64}=(1.0,)) where T
    r = distance/cutOffRadius[1]
    #println("r = $r")
    return r < 1.0 ? (1.0 - r)^2 : 0.0
end

#=function wendland_2_0(distance::Float64, cutOffRadius::Tuple{Float64}=(1.0,))
    r = distance/cutOffRadius[1]
    #println("r = $r")
    return r < 1.0 ? (1.0 - r)^4 *(4.0 * r + 1.0) : 0.0
end

function wendland_4_0(distance::Float64, cutOffRadius::Tuple{Float64}=(1.0,))
    r = distance/cutOffRadius[1]
    #println("r = $r")
    return r < 1.0 ? (1.0 - r)^6 * (35.0 * r^2 + 18.0 * r + 3.0) : 0.0
end

function wendland_6_0(distance::Float64, cutOffRadius::Tuple{Float64}=(1.0,))
    r = distance/cutOffRadius[1]
    #println("r = $r")
    return r < 1.0 ? (1.0 - r)^8* (32.0 * r^3 + 25 * r^2 + 8.0 * r + 1.0) : 0.0
end=#


function polyharmonic(r::T, parameter::Tuple{Float64} = (3.0, )) where T
    k, = parameter
    return mod(k, 2) == 0 ? (r^(k-1))*log(r^r) : r^k
end

function mixed(r::Float64, parameter::Tuple{Function, Float64, Function, Float64} = (multiQuadratic, 1.0, wendland_1_0, 1.0))
    function1, param1, function2, param2 = parameter
    #println("function2 = $(function2(r, (param2, )))")
    return function1(r, (param1, ))*function2(r, (param2, ))
end

function getDistance(currentCoord::AbstractArray{Float64},coordRef::AbstractArray{Float64})
    #println("currentCoord = ", currentCoord)
    #println("coordRef = ", coordRef)
    return norm(currentCoord .- coordRef)
end

function getOptimizedGaussianShapeParameter(coordArray::AbstractArray{Float64}; distantRbfVal = 1e-200)
    if (size(coordArray, 2) == 1)
        coordArray = coordArray'
    end
    dims = size(coordArray, 1)
    maxPos = zeros(Int64, dims)
    minPos = zeros(Int64, dims)
    for dim ∈ 1:dims
        dump, maxPos[dim] = findmax(coordArray[dim,:])
        dump, minPos[dim] = findmin(coordArray[dim, :])
    end
    r_max = 0.0
    #println(dims)
    for dim ∈ 1:dims
        r = getDistance(coordArray[:, maxPos[dim]], coordArray[:, minPos[dim]])
        #println(coordArray[:, maxPos[dim]], coordArray[:, minPos[dim]])
        r_max = max(r, r_max)
    end
    #return sqrt(-log(10^(-5.0)))/r_max
    δ = distantRbfVal
    return sqrt(-log(δ))/r_max
end

"""Generates RBF matrix for a Matrix rand(3)of coordinates with dimension (dim, no of Points)"""
function generateRbfMatrix(coordArray::AbstractArray{Float64}, rbFunction::Function, rbfParameters::Tuple, polynomialOrder::Int64 = -1)

    length_specimen = size(coordArray, 2)
    noOfSpecimens = length_specimen
    if polynomialOrder >= 0
        P = getPolynomial(coordArray, polynomialOrder)
        M = zeros(length_specimen+size(P,2), length_specimen+size(P,2))
        M[length_specimen+1:length_specimen+size(P,2), 1:size(P,1)] .= P'
    else
        M = zeros(length_specimen, length_specimen)
    end
    #M = zeros(length_specimen, length_specimen)
    if length_specimen == 1 && polynomialOrder < 0
        M[1,1] = 1.0
        return Symmetric(M, :L)
    end
    for col ∈ 1:noOfSpecimens
        refCoord = coordArray[:,col]
        for row ∈ col:noOfSpecimens
            r = getDistance(coordArray[:,row], refCoord)
            M[row, col] = rbFunction(r, rbfParameters)
        end
    end
    return Symmetric(M, :L)
end



"""Generates RBF matrix for a Matrix of coordinates with dimension (dim, no of Points). Kept for backward compatibility."""
function generateRbfMatrix(coordArray::AbstractArray{Float64}, specimen::AbstractArray{Float64}, rbFunction::Function, rbfParameters::Tuple, polynomialOrder::Int64 = -1)
    generateRbfMatrix(coordArray, rbFunction, rbfParameters, polynomialOrder)
end

function generateRbfRowForPoint(point::AbstractVector{T}, coordArray::AbstractArray{Float64}, rbFunction::Function, rbfParameters::Tuple, polynomialOrder::Int64 = -1) where T
    dists = point .- coordArray
    length_specimen = size(dists, 2)
    if polynomialOrder >= 0
        P = getPolynomial(point)
        M = zeros(T, 1, size(dists, 2)+size(P,2))
        M[1, size(dists, 2)+1:size(dists, 2)+size(P,2)] = P
    else
        M = zeros(T, 1, size(dists, 2))
    end
    if length_specimen == 1 && polynomialOrder < 0
        M[1,1] = 1.0
        return M
    end
    i = 1
    for dist ∈ eachcol(dists)
        M[i] = rbFunction(norm(dist), rbfParameters)
        i += 1
    end
    return M
end

"""Generates gradient for a row of RBF points. The output is ((rbf+P) x dim) Matrix. (rbf+P) is the sum of RBF points in the matrix
and P is the size of the polynomial that is added to the RBF for better extrapolation properties."""
function generateGradRbfRowForPoint(point::AbstractVector{Float64}, coordArray::AbstractArray{Float64}, rbFunction::Function, rbfParameters::Tuple, polynomialOrder::Int64 = -1) where T
    f(x::T) where T = generateRbfRowForPoint(x, coordArray, rbFunction, rbfParameters, polynomialOrder)
    return ForwardDiff.jacobian(f, point)'
end

function generateRbf(coordArray::AbstractArray{Float64}, specimen::AbstractArray{Float64}, rbFunction::Function, rbfParameters::Tuple, polynomialOrder::Int64 = -1, loocvSettings::Loocv = Loocv(0.0, 0.0, 0);
    method::Symbol = :linear, cutOffRatio = 1e-8, λ = 1e-4)
    if (size(coordArray, 2) == 1)
        coordArray = coordArray'
    end
    if (loocvSettings.start_ϵ != 0.0 && loocvSettings.end_ϵ !=0.0 && loocvSettings.noOfTrials != 0)
        
        rbfParameters = (loocv(coordArray, specimen, rbFunction, 
        loocvSettings.start_ϵ, loocvSettings.end_ϵ, loocvSettings.noOfTrials),)
        #println("rbfParameters = $rbfParameters")
    end
    if method == :linear
        M = generateRbfMatrix(coordArray, specimen, rbFunction, rbfParameters, polynomialOrder)
        f = zeros(size(M,1), size(specimen, 2))
        f[1:size(specimen, 1), :] .= specimen
        w = M\f
    elseif method == :svd
        
        U, λ, Vt = svd(M)
        invS = spzeros(length(λ), length(λ))
        i = 1
        while (i <= length(λ))# && λ[i]/λ[1] >=cutOffRatio)
            if ( λ[i]/λ[1] >=cutOffRatio)
                invS[i,i] = 1/λ[i]
            end
            i += 1
        end
        #w = U*invS*U'*specimen
        w = Vt*invS*U'*specimen
    elseif method == :lagrange
        M = generateRbfMatrix(coordArray, specimen, rbFunction, rbfParameters)
        w = (M'*M + λ*one(M))\(M'*specimen)
    else
        error("Option $method does not exist")
    end
    return Rbf(coordArray, rbFunction, rbfParameters, polynomialOrder, size(specimen, 1), w)
end

function interpolateRbf(positions::AbstractArray{Float64}, rbfInstance::Rbf)
    #=if (size(positions, 2) == 1)
        positions = positions'
    end=#
    length_specimen = rbfInstance.specimenLength#size(rbfInstance.w, 1)
    coordArray = rbfInstance.refPositions
    rbFunction = rbfInstance.rbFunction
    rbfParameters = rbfInstance.rbfParameters
    polynomialOrder = rbfInstance.polynomialOrder
    w = rbfInstance.w
    noOfSpecimens = length_specimen#Int64(length_specimen/specimenDim)

    #@assert noOfSpecimens == size(coordArray, 2) "Length_specimen/specimenDim must be equal to the number of columns in coordArray."

    #=M = zeros(size(positions, 2), length_specimen)
    for col ∈ 1:noOfSpecimens
        #refCoord = positions
        for row ∈ 1:size(positions, 2)
            #r = getDistance(refCoord, coordArray[:,col])
            #rbfVal = rbFunction(r, rbfParameters)
            #M[row, col] = rbfVal
            r = getDistance(positions[:,row], coordArray[:,col])
            M[row, col] = rbFunction(r, rbfParameters)
        end
    end
    if size(rbfInstance.w, 2) ==1
        return (M*rbfInstance.w)
    elseif size(rbfInstance.w, 2, ) == 3
        return reshape(M*rbfInstance.w, 3)
    elseif size(rbfInstance.w, 2) == 4
        return reshape(M*rbfInstance.w, 2,2)
    elseif size(rbfInstance.w, 2) == 9
        return reshape(M*rbfInstance.w, 3,3)
    elseif size(rbfInstance.w, 2) == 81
        return reshape(M*rbfInstance.w, 3,3,3,3)
        error("Unidentified result size of $(size(M*rbfInstance.w))")
    end=#
    
    totalIndependentDims = size(rbfInstance.w, 2)
    totalSols = size(positions, 2)
    result = totalSols == 1 ? zeros(totalIndependentDims) : zeros(totalIndependentDims, totalSols)
    #result = zeros(totalIndependentDims, totalSols)
    M = zeros(totalSols, size(rbfInstance.w, 1))
    if polynomialOrder >= 0
        #println("size of M[:, $length_specimen+1:end] = $(size(M[:, length_specimen+1:end]))")
        #println("getPolynomial(positions, polynomialOrder) = $(getPolynomial(positions, polynomialOrder))")
        #println("positions = $positions")
        #println("size(rbfInstance.w, 2) = $(size(rbfInstance.w, 2))")
        M[:, length_specimen+1:end] .= getPolynomial(positions, polynomialOrder)
    end
    @Threads.threads for row ∈ 1:totalSols
        for col ∈ 1:length_specimen
            r = getDistance(positions[:,row], coordArray[:,col])
            M[row, col] = rbFunction(r, rbfParameters)
        end      
        for independentDim ∈ 1:totalIndependentDims
            for col ∈ 1:size(rbfInstance.w, 1)#length_specimen
                result[independentDim, row] += M[row, col]*w[col, independentDim]
            end
        end
    end
    if totalSols == 1
        if totalIndependentDims == 1
            return reshape(result, 1)
        #Assumption is the solution is part of a fem solution vector
        elseif totalIndependentDims == 2 
            return reshape(result, 2)
        elseif totalIndependentDims == 3
            return reshape(result, 3)
        #####Assumption ends here
        elseif totalIndependentDims == 4
            return reshape(result, 2, 2)
        elseif totalIndependentDims == 9
            return reshape(result, 3, 3)
        elseif totalIndependentDims == 81
            return reshape(result, 3, 3, 3, 3)
        else
            error("Unidentified result size of $totalIndependentDims")
        end
    else
        if totalIndependentDims == 1
            return reshape(result, totalSols, 1)
        #Assumption is the solution is part of a fem solution vector
        elseif totalIndependentDims == 2
            return reshape(result, 2, totalSols)
        elseif totalIndependentDims == 3
            return reshape(result, 3, totalSols)
        #####Assumption ends here    
        elseif totalIndependentDims == 4
            return reshape(result, 2, 2, totalSols)
        elseif totalIndependentDims == 9
            return reshape(result, 3, 3, totalSols)
        elseif totalIndependentDims == 81
            return reshape(result, 3, 3, 3, 3, totalSols)
        else
            error("Unidentified result size of $totalIndependentDims")
        end
    end
end

function plotRbf(rbfInstance::Rbf)
    #specimenDim = rbfInstance.specimenDim
    length_specimen = size(rbfInstance.w, 1)
    coordArray = rbfInstance.refPositions
    rbFunction = rbfInstance.rbFunction
    rbfParameters = rbfInstance.rbfParameters

    noOfSpecimens = length_specimen#Int64(length_specimen/specimenDim)

    r = zeros(noOfSpecimens^2)
    k = 1
    for col ∈ 1:noOfSpecimens
        refCoord = coordArray[:,col]
        for row ∈ 1:noOfSpecimens
            r[k] = getDistance(coordArray[:,row], refCoord)
            k += 1
        end
    end
    max_r = maximum(r)
    min_r = minimum(r)
    p = LinRange(min_r,max_r,200)
    rbfVal = zeros(length(p))
    for i ∈ 1:length(p)
        rbfVal[i] = rbFunction(p[i], rbfParameters)
    end
    plt1 = plot(p, rbfVal, reuse = false, label = "$rbFunction, parameter = $(rbfInstance.rbfParameters), End-Value = $(rbfVal[end]))")
    ylabel!("Radial Basis Function")
    xlabel!("Distance")
    display(plt1)
end
