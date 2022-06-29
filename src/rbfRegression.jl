using LinearAlgebra
include("rbf.jl")

function getSpecimenRbf(centroids::AbstractArray{Float64}, specimenPoints::AbstractArray{Float64}, rbfFunction::Function, rbfParameters::Tuple)
    rowsTotal = size(specimenPoints, 2)
    colsTotal = size(centroids, 2)
    P = zeros(rowsTotal, colsTotal)
    for col ∈ 1:colsTotal
        centroid = @view centroids[:, col]
        for row ∈ 1:rowsTotal
            r = getDistance(specimenPoints[:,row], centroid)
            P[row, col] = rbfFunction(r, rbfParameters)
        end
    end
    return P
end

function getModelCoeffMatrix(specimens::AbstractVecOrMat{Float64}, centroids::AbstractArray{Float64}, 
    specimenPoints::AbstractArray{Float64}, rbfFunction::Function, rbfParameters::Tuple)

    return getSpecimenRbf(centroids::AbstractArray{Float64}, specimenPoints::AbstractArray{Float64}, rbfFunction::Function, rbfParameters)\specimens
end

function getRbfRegressionOutput(centroids::AbstractArray{Float64}, newPoint::AbstractVector{Float64}, 
    coeffMatrix::AbstractVecOrMat{Float64}, rbfFunction::Function, rbfParameters)
    
    colsTotal = size(centroids, 2)
    rowsTotal = 1
    P = zeros(rowsTotal, colsTotal)
    for col ∈ 1:colsTotal
        r = getDistance(newPoint, centroids[:, col])
        P[1, col] = rbfFunction(r, rbfParameters)
    end
    result = P*coeffMatrix
    sizeCoeffMatrix = size(coeffMatrix)
    try
        if  length(sizeCoeffMatrix) == 1
            return result[1]  #is a scalar
        elseif sizeCoeffMatrix[2] <=3
            return reshape(result, sizeCoeffMatrix[2])
        elseif sizeCoeffMatrix[2] <=9
            sqrtSize = Int64(sqrt(sizeCoeffMatrix[2]))
            return reshape(result, sqrtSize, sqrtSize)
        elseif sizeCoeffMatrix[2] <=81
            root4 = Int64(sizeCoeffMatrix[2]^0.25)
            return reshape(result, root4, root4, root4, root4)
        end
    catch
        error("Cannot reshape resulting vector after regression with coeffMatrix column size $(sizeCoeffMatrix[2])")
    end
end