include("rbf.jl")

struct RationalRbf
    refPositions::Array{Float64}
    rbFunction::Function
    rbfParameters::Tuple
    w_p::Array{Float64}
    w_q::Array{Float64}
end

function generateRationalRbf(coordArray::AbstractArray{Float64}, specimen::AbstractArray{Float64}, rbFunction::Function, rbfParameters::Tuple)
    if (size(coordArray, 2) == 1)
        coordArray = coordArray'
    end
    B = generateRbfMatrix(coordArray, specimen, rbFunction, rbfParameters)
    cols = size(specimen, 2)
    rows = size(specimen, 1)
    Binv = inv(B)
    if cols == 1
        w_p = zeros(rows)
        w_q = zeros(rows)
    else
        w_p = zeros(rows, cols)
        w_q = zeros(rows, cols)
    end
    for col ∈ 1:cols
        f = @view specimen[:,col]
        D = Diagonal(f)
        normf2 = sum(f.^2)#norm(f)^2
        S = Diagonal(1 / (f.^2/normf2 .+ 1))*(D*Binv*D/normf2 + Binv)
        q = eigvecs(S)[:, 1]
        p = D*q
        w_p[:, col] = Binv*p
        w_q[:, col] = Binv*q
    end
    return RationalRbf(coordArray, rbFunction, rbfParameters, w_p, w_q)
end

function interpolateRationalRbf(position::AbstractArray{Float64}, rbfInstance::RationalRbf)
    #=if (size(position, 2) == 1)
        position = position'
    end=#
    length_specimen = size(rbfInstance.w_p, 1)
    coordArray = rbfInstance.refPositions
    rbFunction = rbfInstance.rbFunction
    rbfParameters = rbfInstance.rbfParameters
    w_p = rbfInstance.w_p
    w_q = rbfInstance.w_q
    noOfSpecimens = length_specimen#Int64(length_specimen/specimenDim)

    #@assert noOfSpecimens == size(coordArray, 2) "Length_specimen/specimenDim must be equal to the number of columns in coordArray."

    M = zeros(1, length_specimen)
    for col ∈ 1:noOfSpecimens
        refCoord = position
        for row ∈ 1:1
            r = getDistance(coordArray[:,col], refCoord)
            rbfVal = rbFunction(r, rbfParameters)
            M[row, col] = rbfVal
        end
    end
    result = (M*w_p)./(M*w_q)
    if size(w_p, 2) ==1
        return (result)
    elseif size(w_p, 2) == 3
        return reshape(result, 3)
    elseif size(w_p, 2) == 4
        return reshape(result, 2,2)
    elseif size(w_p, 2) == 9
        return reshape(result, 3,3)
    elseif size(w_p, 2) == 81
        return reshape(result, 3,3,3,3)
        error("Unidentified result size of $(size(M*rbfInstance.w))")
    end
end
