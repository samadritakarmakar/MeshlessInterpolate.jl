 function noOfNodesTet(order)
    noOfNodes = 1
    for currentOrder ∈ 1:order
        noOfNodes += Int64((currentOrder+1)*(currentOrder+2)/2)
    end
    return noOfNodes
 end
 
 function buildTetPolynomial(points::AbstractArray{T}, order::Int64 = 1) where T
    @assert size(points, 1) == 3 "buildTetPolynomial is for 3rd dimension only!"
    noOfRowsCols = noOfNodesTet(order)
    P = ones(T, size(points, 2), noOfRowsCols)
    currentCol = 1
    for currentOrder ∈ 0:order
        for power1 ∈ 0:currentOrder
            for power2 ∈ 0:(currentOrder-power1)
                P[:,currentCol] = points[1, :].^abs(currentOrder-power1-power2).*points[2, :].^power2.*points[3, :].^power1
                #println("x^$(abs(currentOrder-power1-power2))*y^$power2*z^$power1")
                currentCol += 1
            end
        end
    end
    return P
 end

 function buildTriPolynomial(points::AbstractArray{T}, order::Int64 = 0) where T
    @assert size(points, 1) == 2 "buildTriPolynomial is for 2nd dimension only!"
    noOfRowsCols = Int64(3+(order-1)*3+(order-2)*(order-1)/2)
    P = ones(T, size(points, 2), noOfRowsCols)
    currentCol = 1
    for currentOrder ∈ 0:order
        for power ∈ 0:currentOrder
            P[:,currentCol] = points[1, :].^abs(currentOrder-power).*points[2, :].^power
            #println("x^$(abs(currentOrder-power))*y^$power")
            currentCol += 1
        end
    end
    return P
 end
 
 function buildLinePolynomial(points::AbstractArray{T}, order::Int64 = 0) where T
    @assert size(points, 1) == 1 "buildLinePolynomial is for 1st dimension only!"
    noOfRowsCols = order+1
    P = ones(T, size(points, 2), noOfRowsCols)
    currentCol = 1
    for currentOrder ∈ 0:order
        P[:,currentCol] = points[1, :].^currentOrder
        #println("x^$currentOrder")
        currentCol += 1
    end
    return P
 end
 
 function buildLinePolynomial(point::T, order::Int64 = 0) where T
    noOfRowsCols = order+1
    P = ones(T, 1, noOfRowsCols)
    currentCol = 1
    for currentOrder ∈ 0:order
        P[:,currentCol] = point.^currentOrder
        #println("x^$currentOrder")
        currentCol += 1
    end
    return P
 end

 function getPolynomial(points::T, order::Int64 = 0) where T
    #if (size(points, 2) == 1)
    #    points = points'
    #end
    if size(points, 1) == 1
        return buildLinePolynomial(points, order)
    elseif size(points, 1) == 2
        return buildTriPolynomial(points, order)
    elseif size(points, 1) == 3
        return buildTetPolynomial(points, order)
    end
 end


 """Returns jacobian of polynomial at a point. Each each row represents diffentation with a dimension
 and each column represents an element of the polynomial"""
 function getPolynomialJacobian(point::AbstractVector{Float64}, order::Int64 = 0)
    P(x::T) where T = getPolynomial(x, order)
    (ForwardDiff.jacobian(P, point))'
 end
