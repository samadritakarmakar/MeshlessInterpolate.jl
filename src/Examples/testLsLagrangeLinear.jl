using Plots
pyplot()
include("../polynomial.jl")
include("../polyRegression.jl")


function testLsLagrangeLinear()
    order = 2
    constrainX = [5.0]
    constrainY = [0.20963]
    #=constrainX = Float64[]
    constrainY = Float64[]=#
    #specimens = [0.32704375, 0.29861727, 0.45921198, 0.42363479, 0.10442125, 
    #    0.13391359, 0.02552699, 0.34928454, 0.25444201, 0.40762849]
    specimens = [0.97590742, 0.88899104, 0.93736413, 0.83567963, 0.60312696,
        0.53561125, 0.87196492, 0.62640086, 0.8125088, 0.50847618]
    specimenPoints = 1.0:1.0:10
    weightMatrix = Diagonal(ones(length(specimens)))
    #weightMatrix = Diagonal(rand(length(specimens)))
    β = getWeighetedLagrangeCoeffLinear(specimens, specimenPoints, weightMatrix, constrainY, constrainX, order)
    Pc = getSpecimenPolynomial(constrainX, order)
    println("At constriant, $(Pc*β)")
    #Plot the data
    data = getPolynomial(collect(1.0:0.1:10.0)', order)*β
    p1 = scatter(1:10, specimens, label = "Samples")
    plot!(p1, 1.0:0.1:10.0, data, label = "Approx O$order")
end