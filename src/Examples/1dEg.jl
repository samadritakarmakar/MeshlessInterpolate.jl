using LinearAlgebra, SparseArrays, Plots, Tensors
include("../rbf.jl")
Plots.pyplot()
function Dim1_Eg()
    #f(x) = exp(x*cos(3*π*x))
    #f(x) = abs(x)
    #f(x) = 1/(1+100.0*x^2)
    #f(x) = x >0.0 ? 2*x+1 : 4*x+ 2
    #f(x) = sum(x.^2)+sum(x)+3.0
    #f(x) = 3x+2.0
    f(x) = x >0.0 ? x^2+ x + 1.0 : 2*x^2+ 2*x + 1.0

    noOfSpcmn =5
    N = noOfSpcmn-1
    startPt = -1.0
    endPt = 1.0
    p = LinRange(startPt,endPt,noOfSpcmn)
    #p = cos.((2*collect(1:noOfSpcmn) .-1)*π ./(2*noOfSpcmn))
    #T = 2.0
    #sort!(p)
    #println(p)
    sp = f.(p)
    #α = 1/N^(-1/4)
    #h = abs(startPt-endPt)/N
    #println("α = ", α, " h^2 = ", h^2)
    #ϵ = 2.0#α/h#3.0
    #ϵ = getOptimizedGaussianShapeParameter(p, distantRbfVal = 1e-200)
    ϵ = 3.0#N/12
    println("OptimizedGaussianShapeParameter = ", ϵ)
    polynomialOrder = 2
    rbf = generateRbf(p, sp, polyharmonic, (ϵ,), polynomialOrder, method = :linear, cutOffRatio = 1e-16, λ = 1e-16)
    println("rbf weights = ")
    display(rbf.w)
    noOfPickPts =Int64(10*noOfSpcmn*abs(startPt-endPt))
    p2 = LinRange(2.0*startPt, 2.0*endPt, noOfPickPts)
    sp2 = interpolateRbf(collect(p2)', rbf)
    #println(sp2)
    plt1 = plot(p2, sp2, reuse = false, label = "RBF Interpolation: ϵ = $ϵ", legend=:bottomright)
    plot!(plt1, p2, f.(p2), label = "Actual Function")
    plot!(plt1, p, sp, label = "Sample Points-$(length(p))", linealpha = 0.0, markershape = :circle)
    ylabel!("Value")
    xlabel!("Position")
    display(plt1)

    plt2 = plot(p2, (abs.(sp2-f.(p2))./abs.(f.(p2))*100), reuse = false, label = "%age Relative Error in Approximation")
    plot!(p, (sp-f.(p)), label = "Sample Points", linealpha = 0.0, markershape = :circle)
    #sp3 = zeros(length(p))
    #for i ∈ 1:length(p)
    #    sp3[i] = interpolateRbf([p[i]], rbf)[1]
    #end
    sp3 = interpolateRbf(collect(p)', rbf)
    plot!(p, (sp3-f.(p)), label = "Error at Sample Points", linealpha = 0.0, markershape = :circle)
    #xlims!(-2.0, 2.0)
    ylims!(0.0, 10.0)
    ylabel!("%age Relative Error")
    xlabel!("Position")
    display(plt2)
    #plotRbf(rbf)

    return nothing
end 
