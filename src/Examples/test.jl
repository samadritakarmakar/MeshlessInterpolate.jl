using LinearAlgebra, SparseArrays, Plots, Tensors
include("../rbf.jl")
Plots.pyplot()
function shapeTest()
    f(ξ) = ξ*(ξ-1.0)
    noOfSpcmn = 6
    
    startPt = -1.0
    endPt = 1.0
    p = p = LinRange(startPt,endPt,noOfSpcmn)
    sp = f.(p)

    ϵ = 0.01#N/12
    println("OptimizedGaussianShapeParameter = ", ϵ)
    rbf = generateRbf(p, sp, multiQuadratic, (ϵ,), method = :lagrange, cutOffRatio = 1e-16, λ = 1e-3)
    noOfPickPts =Int64(10*noOfSpcmn*abs(startPt-endPt))
    p2 = LinRange(1.0*startPt, 1.0*endPt, noOfPickPts)
    sp2 = interpolateRbf(collect(p2)', rbf)
    #println(sp2)
    plt1 = plot(p2, sp2, reuse = false, label = "RBF Interpolation: ϵ = $ϵ")
    plot!(plt1, p2, f.(p2), label = "Actual Function")
    plot!(plt1, p, sp, label = "Sample Points-$(length(p))", linealpha = 0.0, markershape = :circle)
    ylabel!("Value")
    xlabel!("Position")
    display(plt1)
    plt2 = plot(p2, (abs.(sp2-f.(p2))./abs.(f.(p2))*100), reuse = false, label = "%age Relative Error in Approximation")
    plot!(p, (sp-f.(p)), label = "Sample Points", linealpha = 0.0, markershape = :circle)
end 
