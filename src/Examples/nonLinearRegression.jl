using LargeDefs, NLsolve, Tensors
include("../polyRegression.jl")
#Here the Lagrange Strain coefficients are written as 
#   [β_p_11, β_p_21, β_p_31, β_p_22, β_p_32, β_p_33]
#where p represents polynomial degree coefficients.
#This means the vector will look like:
#  [β_1_11, β_2_11, β_3_11, β_1_21, β_2_21, β_3_21, ...]

function getGreenLagrangeStrainAtPoints(βc::Vector{Float64}, P::VecOrMat{Float64})
    noOfPoints, noOfCoeffs = size(P)
    E = zeros(6*noOfPoints)
    for a ∈ 1:noOfPoints
        for ij ∈ 1:6
            #println("\n6*(a-1)+ij $(6*(a-1)+ij)")
            for p ∈ 1:noOfCoeffs
                #println("noOfCoeffs*(ij-1)+ p $(noOfCoeffs*(ij-1)+ p)")
                E[6*(a-1)+ij] += P[a,p]*βc[noOfCoeffs*(ij-1)+ p]
            end
        end
    end
    return E
end

function getGreenLagrangeStrainSymTensorAtPoints(βc::Vector{Float64}, P::Matrix{Float64})
    E_a = getGreenLagrangeStrainAtPoints(βc, P)
    #println("E_a = $(E_a)")
    noOfPoints = Int64(length(E_a)/6)
    E_vec = Vector{SymmetricTensor{2, 3, Float64}}(undef, noOfPoints)
    for a ∈ 1:noOfPoints
        E_vec[a] = SymmetricTensor{2, 3, Float64}(E_a[6*(a-1)+1:6*a])
    end
    return E_vec
end

function getSecondPiolaStressAtPoints(E_vec::Vector{SymmetricTensor{2, 3, Float64}}, model::HyperElasticModel, parameters::Tuple)
    S_vec = Vector{SymmetricTensor{2, 3, Float64}}(undef,length(E_vec))
    for a ∈ 1:length(E_vec)
        S_vec[a] = model.secondPiolaStress(E_vec[a], parameters)
    end
    return S_vec
end

function getErrorGradient(S_vec::Vector{SymmetricTensor{2, 3, Float64}}, P::Matrix{Float64}, energy_Error::Vector{Float64})
    #∂e/∂β_p_ij = S_[ab]_kl (ϕ_a - ψ_a) P_bp
    #since S_[ab]_kl = 0 if a ≂̸ b, 
    #∂e/∂β_p_ij = (ϕ_a - ψ_a) S_a_ij  P_ap
    noOfPoints, noOfCoeffs = size(P)
    ∇error = zeros(6*noOfCoeffs)
    for a ∈ 1:noOfPoints
        for ij ∈ 1:6
            t = energy_Error[a]*S_vec[a].data[ij]
            for p ∈ 1:noOfCoeffs
                ∇error[noOfCoeffs*(ij-1)+ p] += t*P[a,p]
            end
        end
    end
    return ∇error
end

function getMatTangentTensorAtPoints(E_vec::Vector{SymmetricTensor{2, 3, Float64}}, model::HyperElasticModel, parameters::Tuple)
    C_vec = Vector{SymmetricTensor{4, 3, Float64}}(undef,length(E_vec))
    for a ∈ 1:length(E_vec)
        C_vec[a] = model.materialTangentTensor(E_vec[a], parameters)
    end
    return C_vec
end

function getErrorJacobian(S_vec::Vector{SymmetricTensor{2, 3, Float64}}, C_vec::Vector{SymmetricTensor{4, 3, Float64}},
    P::Matrix{Float64}, energy_Error::Vector{Float64})

    noOfPoints, noOfCoeffs = size(P)
    ∇²error = zeros(6*noOfCoeffs, 6*noOfCoeffs)
    for a ∈ 1:noOfPoints
        for kl ∈ 1:6
            S_a_kl = S_vec[a].data[kl]
            for q ∈ 1:noOfCoeffs
                P_aq = P[a,q]
                for ij ∈ 1:6
                    for p ∈ 1:noOfCoeffs
                        ∇²error[noOfCoeffs*(ij-1)+ p, noOfCoeffs*(kl-1)+ q] +=  (C_vec[a].data[6*(kl-1)+ij]*energy_Error[a]+
                        S_vec[a].data[ij]*S_a_kl)*P[a,p]*P_aq
                    end
                end
            end
        end
    end
    return Symmetric(∇²error)
end

function getEnergyError(specimenEnergies::AbstractVector{Float64} , E_vec::Vector{SymmetricTensor{2, 3, Float64}},
    model::HyperElasticModel, parameters::Tuple)

    #E_a = getGreenLagrangeStrainSymTensorAtPoints(βc::Vector{Float64}, P)
    energiesCurrent = zeros(length(E_vec))
    for i ∈ 1:length(energiesCurrent)
        #println("E_a[i] = ")
        #display(E_a[i])
        #println("det (E_a[i]) = $(det(E_a[i]))")
        energiesCurrent[i] = model.strainEnergyDensity(E_vec[i], parameters)
    end
    return energiesCurrent .- specimenEnergies
end

function getModelCoeffMatrixEnergyBased(specimenEnergies::AbstractVector{Float64}, specimenPoints::AbstractVecOrMat{Float64}, order::Int64, 
    model::HyperElasticModel, parameters::Tuple)
    if specimenPoints isa Vector
        P = getPolynomial(specimenPoints', order)
    else
        P = getPolynomial(specimenPoints, order)
    end
    noOfPoints, noOfCoeffs = size(P)
    #β = zeros(6*noOfCoeffs)
    β = rand(6*noOfCoeffs)
    E_a = getGreenLagrangeStrainSymTensorAtPoints(β, P)
    energyError = getEnergyError(specimenEnergies, E_a ,model, parameters)
    S_a = getSecondPiolaStressAtPoints(E_a, model, parameters)
    ∇error = getErrorGradient(S_a, P, energyError)
    println("norm(∇error) = $(norm(∇error))")
    δβ = β .+ 1e-6
    while (norm(δβ)> 1e-8 && norm(∇error) > 1e-8)
        println("norm(δβ) = $(norm(δβ)) norm(∇error) = $(norm(∇error))")
        C_a = getMatTangentTensorAtPoints(E_a, model, parameters)
        ∇²error = getErrorJacobian(S_a, C_a, P, energyError)
        δβ = ∇²error\∇error
        β .-= δβ
        E_a = getGreenLagrangeStrainSymTensorAtPoints(β, P)
        energyError = getEnergyError(specimenEnergies , E_a ,model, parameters)
        S_a = getSecondPiolaStressAtPoints(E_a, model, parameters)
        ∇error = getErrorGradient(S_a, P, energyError)
    end
end