include("../polyRegression.jl")
using ForwardDiff, Plots
function testRegressionKkt()
    order = 2
    constrainX = [5.0, 8.0]
    #constrainY = [0.0, 0.0]
    #constrainY = [0.21, 0.2407]
    #constrainY = [0.21, 0.0]
    #constrainY = [0.20963, 0.2408]
    constrainY = [0.0, 0.2408]
    Pc = getPolynomial([constrainX[1]], order)
    for constrainNo ∈ 2:length(constrainX)
        Pc = vcat(Pc, getPolynomial([constrainX[constrainNo]], order))
    end 
    specimens = [0.32704375, 0.29861727, 0.45921198, 0.42363479, 0.10442125, 
        0.13391359, 0.02552699, 0.34928454, 0.25444201, 0.40762849]
    
    #specimens = [0.97590742, 0.88899104, 0.93736413, 0.83567963, 0.60312696,
    #    0.53561125, 0.87196492, 0.62640086, 0.8125088, 0.50847618]

    specimenPoints = 1.0:1.0:10
    g(βc::T) where T = begin
        _g = constrainY - (Pc*βc)
        return _g
    end
    
    ∇g(βc) = begin
        ForwardDiff.jacobian(g, βc)
        #-Pc
    end

    ∇²g(βc) = begin
        n = length(βc)
        m = length(g(βc))
        return reshape(ForwardDiff.jacobian(x->ForwardDiff.jacobian(g, βc), βc), m, n, n)
    end
    @time β = getModelCoeffMatrixKkt(specimens, specimenPoints, order, g, ∇g, ∇²g)
    println("At constriant, $(Pc*β)")
    #Plot the data
    data = getPolynomial(collect(1.0:0.1:10.0)', order)*β
    p1 = scatter(1:10, specimens, label = "Samples")
    plot!(p1, 1.0:0.1:10.0, data, label = "Approx O$order")
end