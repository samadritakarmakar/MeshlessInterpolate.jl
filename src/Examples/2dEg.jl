using LinearAlgebra, SparseArrays, Plots, Tensors
include("../rbf.jl")
Plots.pyplot()
function Dim2_Eg()
    #f(x) = exp(x*cos(3*π*x))
    #f(x) = x^2*abs(x)-abs(x)
    f(x) = [1/(1+100.0*x[1]^2) + x[2]^2, 1/(1+10.0*x[2]^6) + x[3], 1/(1+1000.0*x[2]^4) + x[1]^5]
    #f(x) = x^2+1e-3
    #f(x) = 3x+2.0

    noOfSpcmn = 13
    N = noOfSpcmn-1
    startPt = [-1.0, -1.0, -1.0]
    endPt = [1.0, 1.0, 1.0]
    p = LinRange(startPt,endPt,noOfSpcmn)
    #p = cos.((2*collect(1:noOfSpcmn) .-1)*π ./(2*noOfSpcmn))
    #T = 2.0
    #sort!(p)
    #println(p)
    sp0 = f.(p)
    p = hcat(p...)
    sp = createSpecimen(Array{Float64, 1})
    for i ∈ 1:length(sp0)
        sp = addSpecimen(sp, sp0[i])
    end
    #α = 1/N^(-1/4)
    #h = abs(startPt-endPt)/N
    #println("α = ", α, " h^2 = ", h^2)
    #ϵ = 2.0#α/h#3.0
    #ϵ = getOptimizedGaussianShapeParameter(p, distantRbfVal = 1e-200)
    ϵ = 3.0#N/12
    #println("OptimizedGaussianShapeParameter = ", ϵ)
    polynomialOrder = 1
    rbf = generateRbf(p, sp, polyharmonic, (ϵ,), polynomialOrder, method = :linear, cutOffRatio = 1e-16, λ = 1e-10)
    
    noOfPickPts =Int64(10*noOfSpcmn*abs(startPt[1]-endPt[1]))
    p2 = LinRange(1.0*startPt, 1.0*endPt, noOfPickPts)
    sp2 = zeros(3, noOfPickPts)
    fp2 = zeros(3, noOfPickPts)
    for i ∈ 1:noOfPickPts
        #sp2[:,i] = interpolateRbf(p2[i], rbf)
        fp2[:,i] = f(p2[i])
    end
    p2 = hcat(p2...)
    sp2 = interpolateRbf(p2, rbf)
    plt1 = plot(p2[1,:], sp2[1,:], reuse = false, label = "RBF Interpolation: ϵ = $ϵ")
    plot!(plt1, p2[1,:], fp2[1,:], label = "Actual Function Dim 1")
    plot!(plt1, p[1,:], sp[:,1], label = "Sample Points-$(size(p,2))", linealpha = 0.0, markershape = :circle)
    ylabel!("Value")
    xlabel!("Position")
    display(plt1)
    plt2 = plot(p2[2,:], sp2[2,:], reuse = false, label = "RBF Interpolation: ϵ = $ϵ")
    plot!(plt2, p2[2,:], fp2[2,:], label = "Actual Function Dim 2")
    plot!(plt2, p[2,:], sp[:,2], label = "Sample Points-$(size(p,2))", linealpha = 0.0, markershape = :circle)
    ylabel!("Value")
    xlabel!("Position")
    display(plt2)
    plt3 = plot(p2[3,:], sp2[3,:], reuse = false, label = "RBF Interpolation: ϵ = $ϵ")
    plot!(plt3, p2[3,:], fp2[3,:], label = "Actual Function Dim 3")
    plot!(plt3, p[3,:], sp[:,3], label = "Sample Points-$(size(p,2))", linealpha = 0.0, markershape = :circle)
    ylabel!("Value")
    xlabel!("Position")
    display(plt3)


    plt4 = plot(p2[1,:], abs.(sp2[1,:]-fp2[1,:])./abs.(fp2[1,:]), reuse = false, label = "Relative Error in Approximation  Dim 1")
    #plot!(plt4, p[]', (sp'-sp'), label = "Sample Points", linealpha = 0.0, markershape = :circle)
    ylabel!("Error")
    xlabel!("Position")
    display(plt4)
    plt5 = plot(p2[2,:], abs.(sp2[2,:]-fp2[2,:])./abs.(fp2[2,:]), reuse = false, label = "Relative Error in Approximation  Dim 2")
    #plot!(plt4, p[]', (sp'-sp'), label = "Sample Points", linealpha = 0.0, markershape = :circle)
    ylabel!("Error")
    xlabel!("Position")
    display(plt5)
    plt6 = plot(p2[3,:], abs.(sp2[3,:]-fp2[3,:])./abs.(fp2[3,:]), reuse = false, label = "Relative Error in Approximation  Dim 3")
    #plot!(plt4, p[]', (sp'-sp'), label = "Sample Points", linealpha = 0.0, markershape = :circle)
    ylabel!("Error")
    xlabel!("Position")
    display(plt6)
    #xlims!(-2.0, 2.0)
    #ylims!(0.0, 1.0)
    #ylabel!("Error")
    #xlabel!("Position")
    #display(plt4)
    plotRbf(rbf)
    return nothing
end 
