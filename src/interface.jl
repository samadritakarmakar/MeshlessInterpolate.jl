struct InterfaceRbf
    refPositions::Array{Float64}
    rbFunction::Function
    rbfParameters::Tuple
    w::Array{Float64}
    interfaceFunction::Function
end


δ(mat1, mat2) = mat1 == mat2 ? 1.0 : 0.0

function generateRbfMatrix(coordArray::AbstractArray{Float64}, specimen::AbstractArray{Float64}, rbFunction::Function, rbfParameters::Tuple, interfaceFunction::Function)
    #=if (size(coordArray, 2) == 1)
        coordArray = coordArray'
    end=#
    
    length_specimen = size(specimen, 1)
    noOfSpecimens = length_specimen#Int64(length_specimen/specimenDim)
    #@assert noOfSpecimens == size(coordArray, 2) "Length_specimen/specimenDim must be equal to the number of columns in coordArray."
    M = zeros(length_specimen, length_specimen)
    for col ∈ 1:noOfSpecimens
        refCoord = coordArray[:,col]
        material1 = interfaceFunction(coordArray[:,col])

        for row ∈ 1:noOfSpecimens
            r = getDistance(coordArray[:,row], refCoord)
            #rbfVal = rbFunction(r, rbfParameters)
            #M[row, col] = rbfVal
            material2 = interfaceFunction(coordArray[:,row])
            M[row, col] = δ(material1, material2)*rbFunction(r, rbfParameters)
        end
    end
    return Symmetric(M)
end

function generateRbf(coordArray::AbstractArray{Float64}, specimen::AbstractArray{Float64}, rbFunction::Function, rbfParameters::Tuple, interfaceFunction::Function)
    if (size(coordArray, 2) == 1)
        coordArray = coordArray'
    end
    w = generateRbfMatrix(coordArray, specimen, rbFunction, rbfParameters, interfaceFunction)\specimen
    return InterfaceRbf(coordArray, rbFunction, rbfParameters, w, interfaceFunction)
end

function interpolateRbf(positions::AbstractArray{Float64}, rbfInstance::InterfaceRbf)
    #=if (size(positions, 2) == 1)
        positions = positions'
    end=#
    length_specimen = size(rbfInstance.w, 1)
    coordArray = rbfInstance.refPositions
    rbFunction = rbfInstance.rbFunction
    rbfParameters = rbfInstance.rbfParameters
    w = rbfInstance.w
    interfaceFunction = rbfInstance.interfaceFunction
    noOfSpecimens = length_specimen
    #=M = zeros(size(positions, 2), length_specimen)
    for col ∈ 1:noOfSpecimens
        #refCoord = positions
        material1 = interfaceFunction(coordArray[:,col])
        for row ∈ 1:size(positions, 2)
            #r = getDistance(refCoord, coordArray[:,col])
            #rbfVal = rbFunction(r, rbfParameters)
            #M[row, col] = rbfVal
            material2 = interfaceFunction(positions[:,row])
            r = getDistance(positions[:,row], coordArray[:,col])
            M[row, col] = δ(material1, material2)*rbFunction(r, rbfParameters)
        end
    end
    return M*rbfInstance.w=#
    totalIndependentDims = size(rbfInstance.w, 2)
    result = totalSols == 1 ? zeros(totalIndependentDims) : zeros(totalIndependentDims, totalSols)
    #result = zeros(totalIndependentDims, totalSols)
    M = zeros(totalSols, length_specimen)
    @Threads.threads for row ∈ 1:totalSols
        material2 = interfaceFunction(positions[:,row])
        for col ∈ 1:length_specimen
            material1 = interfaceFunction(coordArray[:,col])
            r = getDistance(positions[:,row], coordArray[:,col])
            M[row, col] = δ(material1, material2)*rbFunction(r, rbfParameters)
        end
        for independentDim ∈ 1:totalIndependentDims
            for col ∈ 1:length_specimen
                result[independentDim, row] += M[row, col]*w[col, independentDim]
            end
        end
    end
    if totalSols == 1
        if totalIndependentDims == 1
            return reshape(result, 1)
        elseif totalIndependentDims == 3
            return reshape(result, 3)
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
        elseif totalIndependentDims == 3
            return reshape(result, 3, totalSols)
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

function plotRbf(rbfInstance::InterfaceRbf)
    refPositions = rbfInstance.refPositions
    rbFunction = rbfInstance.rbFunction
    rbfParameters = rbfInstance.rbfParameters
    w = rbfInstance.w
    plotRbf(Rbf(refPositions, rbFunction, rbfParameters, w))
end

