#include("polynomial.jl")

function getSpecimenPolynomial(specimenPoints::AbstractVector{Float64}, order::Int64)
    return getPolynomial(specimenPoints', order)
end

function getSpecimenPolynomial(specimenPoints::AbstractMatrix{Float64}, order::Int64)
    return getPolynomial(specimenPoints, order)
end

function getModelCoeffMatrix(specimens::AbstractVecOrMat{Float64}, specimenPoints::AbstractVecOrMat{Float64}, order::Int64)
    return getSpecimenPolynomial(specimenPoints, order)\specimens
end

function getRidgeModelCoeffMatrix(specimens::AbstractVecOrMat{Float64}, specimenPoints::AbstractVecOrMat{Float64}, order::Int64, λ::Float64)
    P = getSpecimenPolynomial(specimenPoints, order)
    PtP = P' * P
    return (PtP .+ λ*one(PtP))\(P'*specimens)
end

function getPolyRegressionOutput(newPoints::AbstractVector{Float64}, coeffMatrix::AbstractVecOrMat{Float64}, order::Int64)
    r = getPolynomial(newPoints, order)*coeffMatrix
    sizeCoeffMatrix = size(coeffMatrix)
    try
        if sizeCoeffMatrix[2] == 1
            return r[1]  #is a scalar
        elseif sizeCoeffMatrix[2] <=3
            return reshape(r, sizeCoeffMatrix[2])
        elseif sizeCoeffMatrix[2] <=9
            sqrtSize = Int64(sqrt(sizeCoeffMatrix[2]))
            return reshape(r, sqrtSize, sqrtSize)
        elseif sizeCoeffMatrix[2] <=81
            root4 = Int64(sizeCoeffMatrix[2]^0.25)
            return reshape(r, root4, root4, root4, root4)
        end
    catch
        error("Cannot reshape resulting vector after regression with coeffMatrix column size $(sizeCoeffMatrix[2])")
    end
end