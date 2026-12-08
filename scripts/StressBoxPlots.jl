# Script to make scatter plots of Peff along boundary cells to back claims of sign 

using DrWatson
using DiscreteCalculus
using CairoMakie
using StaticArrays
using VertexModel
using LinearAlgebra
using SparseArrays
using Random
using Colors 
using JLD2
using Dates
using FromFile
using InvertedIndices
using LaTeXStrings
using Dates 
using CircularArrays
using OrdinaryDiffEq
using Printf
using DiffEqCallbacks
using DiscreteCalculus


# Date string to define the folder we will save to: 
dateString = "26-09-10-10-49-26"
# Vector of paths to data we want to calculate from:
 # List of paths to JLD2 files IN ORDER from (O) to (V)
jld2pathVec = ["data/multipleRuns/26-09-10-10-49-26/(O)/26-11-30-13-21-04_nCells=1273_Λ_AA=-0.2_Λ_AB=-0.2_Λ_BB=-0.2_β=0.0_γ=0.05/frameData/systemData040.jld2", #(O)
                "data/multipleRuns/26-09-10-10-49-26/(P)/(P)_equilibriumPhase.jld2",#(P)
                "data/multipleRuns/26-09-10-10-49-26/(Q)/(Q)_equilibriumPhase.jld2",#(Q)
                "data/multipleRuns/26-09-10-10-49-26/(R)/(R)_equilibriumPhase.jld2",#(R)
                "data/multipleRuns/26-09-10-10-49-26/(S)/(S)_equilibriumPhase.jld2",#(S)
                "data/multipleRuns/26-09-10-10-49-26/(T)/(T)_equilibriumPhase.jld2",#(T)
                "data/multipleRuns/26-09-10-10-49-26/(U)/(U)_equilibriumPhase.jld2",#(U)
                "data/multipleRuns/26-09-10-10-49-26/(V)/(V)_equilibriumPhase.jld2",#(V)
                # "data/multipleRuns/26-09-10-10-49-26/(KRAS V12 TEST 1)/26-10-21-09-55-13_nCells=1273_Λ_AA=-0.325_Λ_AB=-0.2_Λ_BB=-0.075_β=0.0_γ=0.05/frameData/systemData072.jld2",#(KRAS V12 TEST 2)
                # "data/multipleRuns/26-09-10-10-49-26/(Kappa=0 test 1)/26-10-27-04-36-33_nCells=1273_Λ_AA=-0.25_Λ_AB=-0.2_Λ_BB=-0.25_β=0.0_γ=0.05/frameData/systemData074.jld2", #(Kappa=0 test 1)
                # "data/multipleRuns/26-09-10-10-49-26/(Kappa=0 test 2)/26-10-27-18-08-57_nCells=1115_Λ_AA=-0.339_Λ_AB=-0.2_Λ_BB=-0.105_β=0.0_γ=0.05/frameData/systemData053.jld2", #(Kappa=0 test 2)
                # "data/multipleRuns/26-09-10-10-49-26/(Kappa = 0 test 3)/26-11-06-05-04-18_nCells=1273_Λ_AA=-0.105_Λ_AB=-0.2_Λ_BB=-0.339_β=0.0_γ=0.05/frameData/systemData064.jld2",#(Kappa=0 test 3)
                # "data/multipleRuns/26-09-10-10-49-26/(Kappa negative test 1)/26-11-11-10-07-10_nCells=1273_Λ_AA=-0.2_Λ_AB=-0.2_Λ_BB=-0.339_β=0.0_γ=0.05/frameData/systemData059.jld2",#"K<0 test 1",
                # "data/multipleRuns/26-09-10-10-49-26/(Kappa negative test 2)/26-11-11-10-08-21_nCells=1273_Λ_AA=-0.2_Λ_AB=-0.2_Λ_BB=-0.3_β=0.0_γ=0.05/frameData/systemData059.jld2",#"K<0 test 2"
                # "data/multipleRuns/26-09-10-10-49-26/(Kappa positive test 2)/26-11-11-10-11-00_nCells=1273_Λ_AA=-0.339_Λ_AB=-0.2_Λ_BB=-0.2_β=0.0_γ=0.05/frameData/systemData057.jld2",#"K<0 test 3"
                # "data/multipleRuns/26-09-10-10-49-26/(Kappa positive test 1)/26-11-11-10-10-06_nCells=1273_Λ_AA=-0.3_Λ_AB=-0.2_Λ_BB=-0.2_β=0.0_γ=0.05/frameData/systemData060.jld2",#"K>0 test 1"
                # "data/multipleRuns/26-09-10-10-49-26/(Kappa negative test 3)/26-11-11-10-09-15_nCells=1273_Λ_AA=-0.25_Λ_AB=-0.2_Λ_BB=-0.3_β=0.0_γ=0.05/frameData/systemData059.jld2",#"K>0 test 2"
                ]

parameterLabelVec = ["O","P","Q","R",
    "S",
    "T","U","V",
    # ,"(KRASV12 TEST 2)"
    # "Kappa=0 test 1",
    # "Kappa=0 test 2",
    # "Kappa=0 test 3",
    # "K<0 test 1",
    # "K<0 test 2",
    # "K<0 test 3",
    # "K>0 test 1",
    # "K>0 test 2",
    ]


# decide which property we would like to scatter 
plotPeffOnBoundary = false
plotξsAcrossMonolayer = false
plotPeffAcrossMonolayer = false
plotCSAcrossMonolayer = false
plotAreasAcrossMonolayer = false
plotCircularityAcrossMonolayer = false
calculatePeffBalance = true
calculateDevBalance = false

# Orange family — boundary_A relates to exterior
exteriorColor  = RGB(255/255, 178/255, 102/255)   # light orange (existing)
boundaryAColor = RGB(204/255, 102/255,   0/255)   # darker/burnt orange

# Blue family — boundary_B relates to interior
interiorColor  = RGB(102/255, 178/255, 255/255)   # light blue (existing)
boundaryBColor = RGB(  0/255,  76/255, 153/255)   # darker/navy blue


if plotPeffOnBoundary

    set_theme!(figure_padding=1, backgroundcolor=(:white,1.0), font="Helvetica")
    fig = Figure(size=(1800,600))

    # Initialise figure: 
    grid = fig[1,1] = GridLayout()
    ax = Axis(grid[1,1],
        xticks = (1:length(parameterLabelVec),parameterLabelVec),
        xlabel = "Simulation label",
        ylabel = "Peff")

    

    for (simIdx, jld2pathString) in enumerate(jld2pathVec)

        parameterSetLabel = parameterLabelVec[simIdx]

        R = load(jld2pathString,"R")
        params = load(jld2pathString,"params")
        matrices = load(jld2pathString,"matrices")

        @unpack A, B, C, edgeLabels, cellLabels, P_effs, ξs = matrices
        @unpack nCells = params

        # Initialise vectors for each group: 
        boundaryPeffs_A = []
        boundaryPeffs_B = []

        # Fill in values along the composite boundary: 
        interfaceBoundaryEdges = findall(x -> x==2, edgeLabels)
        interfaceBoundaryCells = Int[]
        for j in interfaceBoundaryEdges
            incidentCells = findall(x->x!=0, @view B[:,j])
            push!(interfaceBoundaryCells, incidentCells...)
        end
        unique!(interfaceBoundaryCells)
        for i in interfaceBoundaryCells
            if cellLabels[i] == 0
                push!(boundaryPeffs_A,P_effs[i])
            elseif cellLabels[i] == 1
                push!(boundaryPeffs_B,P_effs[i])
            end
        end

        # Plot this simulation's three groups immediately, dodged side by side
        boxplot!(ax, fill(simIdx, length(boundaryPeffs_B)), boundaryPeffs_B,
            dodge = fill(2, length(boundaryPeffs_B)), n_dodge = 2, color =interiorColor, width = 0.7)
        boxplot!(ax, fill(simIdx, length(boundaryPeffs_A)), boundaryPeffs_A,
            dodge = fill(3, length(boundaryPeffs_A)), n_dodge = 2, color =exteriorColor, width = 0.7)

    end
    display(fig)
end


if plotξsAcrossMonolayer

    set_theme!(figure_padding=1, backgroundcolor=(:white,1.0), font="Helvetica")
    fig = Figure(size=(1200,600))

    # Initialise figure: 
    grid = fig[1,1] = GridLayout()
    ax = Axis(grid[1,1],
        xticks = (1:length(parameterLabelVec),parameterLabelVec),
        xlabel = "Simulation label",
        ylabel = "ξᵢ")


    for (simIdx, jld2pathString) in enumerate(jld2pathVec)

        parameterSetLabel = parameterLabelVec[simIdx]

        R = load(jld2pathString,"R")
        params = load(jld2pathString,"params")
        matrices = load(jld2pathString,"matrices")

        @unpack A, B, C, edgeLabels, cellLabels, P_effs, ξs, boundaryEdges, cellAreas = matrices
        @unpack nCells = params

        # Initialise vectors for each group: 
        boundaryξs_A = []
        boundaryξs_B = []
        interiorξs = []
        exteriorξs = []
        peripheryξs = []

        
        # Fill in values along the composite boundary: 
        interfaceBoundaryEdges = findall(x -> x==2, edgeLabels)
        interfaceBoundaryCells = Int[]
        for j in interfaceBoundaryEdges
            incidentCells = findall(x->x!=0, @view B[:,j])
            push!(interfaceBoundaryCells, incidentCells...)
        end
        unique!(interfaceBoundaryCells)
        for i in interfaceBoundaryCells
            if cellLabels[i]==0
                push!(boundaryξs_A, cellAreas[i]*ξs[i])
            elseif cellLabels[i]==1
                push!(boundaryξs_B, cellAreas[i]*ξs[i])
            end
        end

        peripheryCells = unique(getindex.(findall(x -> x != 0, @view(B[:, findall(x -> x!=0, boundaryEdges)])), 1))
        for i in peripheryCells
            push!(peripheryξs,cellAreas[i]*ξs[i])
        end

        # Fill in values on the interior/exterior 
        for i in 1:nCells
            if cellLabels[i] == 0 && !(i in interfaceBoundaryCells) && !(i in peripheryCells)
                push!(exteriorξs, cellAreas[i]*ξs[i])
            elseif cellLabels[i] == 1 && !(i in interfaceBoundaryCells) && !(i in peripheryCells)
                push!(interiorξs, cellAreas[i]*ξs[i])
            end
        end

        
        # Plot this simulation's three groups immediately, dodged side by side
        boxplot!(ax, fill(simIdx, length(boundaryξs_A)), boundaryξs_A,
                dodge = fill(1, length(boundaryξs_A)), n_dodge = 4,
                color = boundaryAColor,
                width = 0.7)
        boxplot!(ax, fill(simIdx, length(exteriorξs)), exteriorξs,
            dodge = fill(2, length(exteriorξs)), n_dodge = 4, color =exteriorColor, width = 0.7)

        boxplot!(ax, fill(simIdx, length(boundaryξs_B)), boundaryξs_B,
            dodge = fill(3, length(boundaryξs_B)), n_dodge = 4, color=boundaryBColor, width = 0.7)
        if !isempty(interiorξs)
            boxplot!(ax, fill(simIdx, length(interiorξs)), interiorξs,
            dodge = fill(4, length(interiorξs)), n_dodge = 4, color =interiorColor, width = 0.7)
        end
        
    end
    save(datadir("multipleRuns",dateString,"ξsGlobalPlot.png"),fig)



end

if plotPeffAcrossMonolayer

    set_theme!(figure_padding=1, backgroundcolor=(:white,1.0), font="Helvetica")
    fig = Figure(size=(1200,600))

    # Initialise figure: 
    grid = fig[1,1] = GridLayout()
    ax = Axis(grid[1,1],
        xticks = (1:length(parameterLabelVec),parameterLabelVec),
        xlabel = "Simulation label",
        ylabel = "Peff")

    

    for (simIdx, jld2pathString) in enumerate(jld2pathVec)

        parameterSetLabel = parameterLabelVec[simIdx]

        R = load(jld2pathString,"R")
        params = load(jld2pathString,"params")
        matrices = load(jld2pathString,"matrices")

        @unpack A, B, C, edgeLabels, cellLabels, P_effs, ξs, boundaryEdges, cellAreas = matrices
        @unpack nCells = params

        

        # Initialise vectors for each group: 
        boundaryPeffsA = []
        boundaryPeffsB = []
        interiorPeffs = []
        exteriorPeffs = []
        peripheryPeffs = []

        # Fill in values along the composite boundary: 
        interfaceBoundaryEdges = findall(x -> x==2, edgeLabels)
        interfaceBoundaryCells = Int[]
        for j in interfaceBoundaryEdges
            incidentCells = findall(x->x!=0, @view B[:,j])
            push!(interfaceBoundaryCells, incidentCells...)
        end
        unique!(interfaceBoundaryCells)
        for i in interfaceBoundaryCells
            if cellLabels[i]==0
                push!(boundaryPeffsA, cellAreas[i]*P_effs[i])
            elseif cellLabels[i]==1
                push!(boundaryPeffsB, cellAreas[i]*P_effs[i])
            end
        end
        peripheryCells = unique(getindex.(findall(x -> x != 0, @view(B[:, findall(x -> x!=0, boundaryEdges)])), 1))
        for i in peripheryCells
            push!(peripheryPeffs,cellAreas[i]*P_effs[i])
        end

        # Fill in values on the interior/exterior 
        for i in 1:nCells
            if cellLabels[i] == 0 && !(i in interfaceBoundaryCells) && !(i in peripheryCells)
                push!(exteriorPeffs, cellAreas[i]*P_effs[i])
            elseif cellLabels[i] == 1 && !(i in interfaceBoundaryCells) && !(i in peripheryCells)
                push!(interiorPeffs, cellAreas[i]*P_effs[i])
            end
        end

        # Plot this simulation's three groups immediately, dodged side by side
        boxplot!(ax,fill(simIdx,length(boundaryPeffsA)),boundaryPeffsA,
            dodge = fill(1,length(boundaryPeffsA)),n_dodge = 4,color = boundaryAColor, width=0.7)
        boxplot!(ax, fill(simIdx, length(exteriorPeffs)), exteriorPeffs,
            dodge = fill(2, length(exteriorPeffs)), n_dodge = 4, color =exteriorColor, width = 0.7)
        boxplot!(ax,fill(simIdx,length(boundaryPeffsB)),boundaryPeffsB,
            dodge = fill(3,length(boundaryPeffsB)),n_dodge = 4,color = boundaryBColor, width=0.7)
        if !isempty(interiorPeffs)
            boxplot!(ax, fill(simIdx, length(interiorPeffs)), interiorPeffs,
                dodge = fill(4, length(interiorPeffs)), n_dodge = 4, color =interiorColor, width = 0.7)
        end
    end
    save(datadir("multipleRuns",dateString,"PeffsGlobalPlot.png"),fig)
end

if plotAreasAcrossMonolayer
     set_theme!(figure_padding=1, backgroundcolor=(:white,1.0), font="Helvetica")
    fig = Figure(size=(1200,600))

    # Initialise figure: 
    grid = fig[1,1] = GridLayout()
    ax = Axis(grid[1,1],
        xticks = (1:length(parameterLabelVec),parameterLabelVec),
        xlabel = "Simulation label",
        ylabel = "Areas")

   

    for (simIdx, jld2pathString) in enumerate(jld2pathVec)

        parameterSetLabel = parameterLabelVec[simIdx]

        R = load(jld2pathString,"R")
        params = load(jld2pathString,"params")
        matrices = load(jld2pathString,"matrices")

        @unpack A, B, C, edgeLabels, cellLabels, cellAreas, ξs, boundaryEdges = matrices
        @unpack nCells = params

        

        # Initialise vectors for each group: 
        boundaryAreasA = []
        boundaryAreasB = []
        interiorAreas = []
        exteriorAreas = []
        peripheryAreas = []

        # Fill in values along the composite boundary: 
        interfaceBoundaryEdges = findall(x -> x==2, edgeLabels)
        interfaceBoundaryCells = Int[]
        for j in interfaceBoundaryEdges
            incidentCells = findall(x->x!=0, @view B[:,j])
            push!(interfaceBoundaryCells, incidentCells...)
        end
        unique!(interfaceBoundaryCells)
        for i in interfaceBoundaryCells
            if cellLabels[i]==0
                push!(boundaryAreasA, cellAreas[i])
            elseif cellLabels[i]==1
                push!(boundaryAreasB, cellAreas[i])
            end
        end
        peripheryCells = unique(getindex.(findall(x -> x != 0, @view(B[:, findall(x -> x!=0, boundaryEdges)])), 1))
        for i in peripheryCells
            push!(peripheryAreas,cellAreas[i])
        end

        # Fill in values on the interior/exterior 
        for i in 1:nCells
            if cellLabels[i] == 0 && !(i in interfaceBoundaryCells) && !(i in peripheryCells)
                push!(exteriorAreas, cellAreas[i])
            elseif cellLabels[i] == 1 && !(i in interfaceBoundaryCells) && !(i in peripheryCells)
                push!(interiorAreas, cellAreas[i])
            end
        end

        # Plot this simulation's three groups immediately, dodged side by side
        boxplot!(ax,fill(simIdx,length(boundaryAreasA)),boundaryAreasA,
            dodge = fill(1,length(boundaryAreasA)),n_dodge = 4,color = boundaryAColor, width=0.7)
        boxplot!(ax, fill(simIdx, length(exteriorAreas)), exteriorAreas,
            dodge = fill(2, length(exteriorAreas)), n_dodge = 4, color =exteriorColor, width = 0.7)
        boxplot!(ax,fill(simIdx,length(boundaryAreasB)),boundaryAreasB,
            dodge = fill(3,length(boundaryAreasB)),n_dodge = 4,color = boundaryBColor, width=0.7)
        if !isempty(interiorAreas)
            boxplot!(ax, fill(simIdx, length(interiorAreas)), interiorAreas,
                dodge = fill(4, length(interiorAreas)), n_dodge = 4, color =interiorColor, width = 0.7)
        end
    end
    save(datadir("multipleRuns",dateString,"AreasGlobalPlot.png"),fig)
end

if plotCircularityAcrossMonolayer
     set_theme!(figure_padding=1, backgroundcolor=(:white,1.0), font="Helvetica")
    fig = Figure(size=(1200,600))

    # Initialise figure: 
    grid = fig[1,1] = GridLayout()
    ax = Axis(grid[1,1],
        xticks = (1:length(parameterLabelVec),parameterLabelVec),
        xlabel = "Simulation label",
        ylabel = "Circularity")

    
    for (simIdx, jld2pathString) in enumerate(jld2pathVec)

        parameterSetLabel = parameterLabelVec[simIdx]

        R = load(jld2pathString,"R")
        params = load(jld2pathString,"params")
        matrices = load(jld2pathString,"matrices")

        @unpack A, B, C, edgeLabels, cellLabels, cellAreas, cellPerimeters, ξs, boundaryEdges = matrices
        @unpack nCells = params

        

        # Initialise vectors for each group: 
        boundaryCircularitysA = []
        boundaryCircularitysB = []
        interiorCircularitys = []
        exteriorCircularitys = []
        peripheryCircularitys = []

        # Fill in values along the composite boundary: 
        interfaceBoundaryEdges = findall(x -> x==2, edgeLabels)
        interfaceBoundaryCells = Int[]
        for j in interfaceBoundaryEdges
            incidentCells = findall(x->x!=0, @view B[:,j])
            push!(interfaceBoundaryCells, incidentCells...)
        end
        unique!(interfaceBoundaryCells)
        for i in interfaceBoundaryCells
            if cellLabels[i]==0
                push!(boundaryCircularitysA, cellPerimeters[i]/sqrt(cellAreas[i]))
            elseif cellLabels[i]==1
                push!(boundaryCircularitysB, cellPerimeters[i]/sqrt(cellAreas[i]))
            end
        end
        peripheryCells = unique(getindex.(findall(x -> x != 0, @view(B[:, findall(x -> x!=0, boundaryEdges)])), 1))
        for i in peripheryCells
            push!(peripheryCircularitys,cellPerimeters[i]/sqrt(cellAreas[i]))
        end

        # Fill in values on the interior/exterior 
        for i in 1:nCells
            if cellLabels[i] == 0 && !(i in interfaceBoundaryCells) && !(i in peripheryCells)
                push!(exteriorCircularitys, cellPerimeters[i]/sqrt(cellAreas[i]))
            elseif cellLabels[i] == 1 && !(i in interfaceBoundaryCells) && !(i in peripheryCells)
                push!(interiorCircularitys, cellPerimeters[i]/sqrt(cellAreas[i]))
            end
        end

        # Plot this simulation's three groups immediately, dodged side by side
        boxplot!(ax,fill(simIdx,length(boundaryCircularitysA)),boundaryCircularitysA,
            dodge = fill(1,length(boundaryCircularitysA)),n_dodge = 4,color = boundaryAColor, width=0.7)
        boxplot!(ax, fill(simIdx, length(exteriorCircularitys)), exteriorCircularitys,
            dodge = fill(2, length(exteriorCircularitys)), n_dodge = 4, color =exteriorColor, width = 0.7)
        boxplot!(ax,fill(simIdx,length(boundaryCircularitysB)),boundaryCircularitysB,
            dodge = fill(3,length(boundaryCircularitysB)),n_dodge = 4,color = boundaryBColor, width=0.7)
        if !isempty(interiorCircularitys)
            boxplot!(ax, fill(simIdx, length(interiorCircularitys)), interiorCircularitys,
                dodge = fill(4, length(interiorCircularitys)), n_dodge = 4, color =interiorColor, width = 0.7)
        end
    end
    save(datadir("multipleRuns",dateString,"CircularitysGlobalPlot.png"),fig)
end

if plotCSAcrossMonolayer

    set_theme!(figure_padding=1, backgroundcolor=(:white,1.0), font="Helvetica")
    fig = Figure(size=(1200,600))

    # Initialise figure: 
    grid = fig[1,1] = GridLayout()
    ax = Axis(grid[1,1],
        xticks = (1:length(parameterLabelVec),parameterLabelVec),
        xlabel = "Simulation label",
        ylabel = "Couple Stress")

    

    for (simIdx, jld2pathString) in enumerate(jld2pathVec)

        parameterSetLabel = parameterLabelVec[simIdx]

        R = load(jld2pathString,"R")
        params = load(jld2pathString,"params")
        matrices = load(jld2pathString,"matrices")

        @unpack A, B, C, F, edgeLabels, cellLabels, P_effs, ξs, boundaryEdges, boundaryVertices = matrices
        @unpack nCells = params

        h = hNetwork(R,A,B,F)
        coupleStresses = -curlᵛ(R,A,B,h)

        coupleStressAA = []
        coupleStressBB = []
        coupleStressAB = []

        # Fill in values along the composite boundary: 
        interfaceBoundaryEdges = findall(x -> x==2, edgeLabels)
        interfaceBoundaryVertices = Int[]
        for j in interfaceBoundaryEdges
            incidentVertices = findall(x->x!=0, @view A[j,:])
            push!(interfaceBoundaryVertices, incidentVertices...)
        end
        unique!(interfaceBoundaryVertices)
        for k in interfaceBoundaryVertices
            push!(coupleStressAB,abs(coupleStresses[k]))
        end

        BBEdges = findall(x -> x==1, edgeLabels)
        BBVertices = Int[]
        for j in BBEdges 
            incidentVertices = findall(x->x!=0, @view A[j,:])
            for k in incidentVertices
                # Check that this vertex hasn't already been counted on the interface: 
                if !(k in interfaceBoundaryVertices)
                    push!(BBVertices, k)
                end
            end
        end
        unique!(BBVertices)
        for k in BBVertices 
            push!(coupleStressBB, abs(coupleStresses[k]))
        end

        AAEdges = findall(x -> x==0, edgeLabels)
        AAVertices = Int[]
        for j in AAEdges 
            incidentVertices = findall(x->x!=0, @view A[j,:])
            for k in incidentVertices
                # Check that this vertex hasn't already been counted on the interface: 
                if !(k in interfaceBoundaryVertices)
                    push!(AAVertices, k)
                end
            end
        end
        unique!(AAVertices)

        boundaryVerticesIndex = findall(x -> x!=0, boundaryVertices)
        for k in AAVertices 
            if !(k in boundaryVerticesIndex) # Exclude peripheral vertices
                push!(coupleStressAA, abs(coupleStresses[k]))
            end
        end


        # Plot this simulation's three groups immediately, dodged side by side
        boxplot!(ax,fill(simIdx,length(coupleStressAA)),coupleStressAA,
            dodge = fill(1,length(coupleStressAA)),n_dodge = 3,color = exteriorColor, width=0.7)
        boxplot!(ax, fill(simIdx, length(coupleStressBB)), coupleStressBB,
            dodge = fill(2, length(coupleStressBB)), n_dodge = 3, color =interiorColor, width = 0.7)
        boxplot!(ax,fill(simIdx,length(coupleStressAB)),coupleStressAB,
            dodge = fill(3,length(coupleStressAB)),n_dodge = 3,color =:grey, width=0.7)


    end

    save(datadir("multipleRuns",dateString,"CoupleStressesBoxPlot.png"),fig)



end

if calculatePeffBalance

    # Looking at Young-Laplace equation (A8), let's see if there is dominant balance between pairs of terms on RHS.
    # We expect LHS = 0 when summing over the whole monolayer

    function fmtval(x)
        s = @sprintf("%.4g", abs(x))
        # wrap in math mode if scientific notation
        s = occursin("e", s) ? "$(replace(s, "e" => "e^{"))}\$" : s*"\$"
        return (x >= 0 ? "\$+ " : "\$-") * s
    end

    rows = []

    for (simIdx, jld2pathString) in enumerate(jld2pathVec)

        parameterSetLabel = parameterLabelVec[simIdx]

        R = load(jld2pathString,"R")
        params = load(jld2pathString,"params")
        matrices = load(jld2pathString,"matrices")

        @unpack nCells,
                Λ_AA,
                Λ_BB,
                Λ_AB = params
        @unpack cellAreas, 
                cellPerimeters,
                cellPressures, 
                cellTensions, 
                P_effs, 
                cellLabels, 
                edgeLabels,
                boundaryEdges, 
                edgeLengths,
                B = matrices

        peripheryCells = unique(getindex.(findall(x -> x != 0, @view(B[:, findall(x -> x!=0, boundaryEdges)])), 1))
        compositeBoundaryEdges = findall(x -> x==2, edgeLabels)

        compositeBoundaryLength = sum(edgeLengths[j] for j in compositeBoundaryEdges)

        A_iPeff_A_periph = 0
        A_iPeff_A_bulk = 0
        A_iPeff_B = 0
        A_iPeffTotal = 0

        tensionTerm = 0.5 * compositeBoundaryLength * (Λ_AB  - (Λ_AA + Λ_BB)/2)

        for i in 1:nCells

            A_iPeffTotal += cellAreas[i]*P_effs[i]

            if cellLabels[i] == 0

                if i in peripheryCells
                    A_iPeff_A_periph += cellAreas[i] * cellPressures[i] + 0.5 * cellPerimeters[i] * (cellTensions[i] + 0.5*Λ_AA)
                else
                    A_iPeff_A_bulk += cellAreas[i] * cellPressures[i] + 0.5 * cellPerimeters[i] * (cellTensions[i] + 0.5*Λ_AA)
                end


            elseif cellLabels[i] == 1
                
                A_iPeff_B += cellAreas[i] * cellPressures[i] + 0.5 * cellPerimeters[i] * (cellTensions[i] + 0.5*Λ_BB)
            end

        end

        push!(rows, (parameterSetLabel, A_iPeffTotal, A_iPeff_B,
                     A_iPeff_A_bulk, A_iPeff_A_periph, tensionTerm))

        # println(parameterSetLabel)
        # println("ΣᵢAᵢPeffᵢ = ", A_iPeffTotal)
        # println(" ΣᵢAᵢPeffᴮᵢ = ",A_iPeff_B)
        # println(" ΣᵢAᵢPeffᴬᵢ, i in bulk = ",A_iPeff_A_bulk)
        # println(" ΣᵢAᵢPeffᴬᵢ, i  on periphery = ",A_iPeff_A_periph)
        # println("Tension term = ", tensionTerm)

        # println(A_iPeff_B + A_iPeff_A_bulk + A_iPeff_A_periph + tensionTerm)


        # println(A_iPeff_A + A_iPeff_B)

        # println(abs(A_iPeff_A + A_iPeff_B)/(abs(A_iPeff_A)+abs(A_iPeff_B)))
    end

    # Print LaTeX table
    println(raw"\begin{tabular}{c|c|c|c|c|c}")
    println(raw"    Simulation label & $\sum_{i\in A_b} A_iP_{\text{eff},i}^A$ & $\sum_{i\in A_p} A_iP_{\text{eff},i}^A$ & $\sum_{i\in B} A_iP_{\text{eff},i}^B$ & $\frac{1}{2}\gamma_{AB}L_{\text{interface}}$ & $\sum_i A_iP_{\text{eff},i}$ \\")
    println(raw"    \hline")
    for (label, total, B_val, A_bulk, A_periph, tension) in rows
        println("    $label & $(fmtval(A_bulk)) & $(fmtval(A_periph)) & $(fmtval(B_val)) & $(fmtval(tension)) & $(fmtval(total)) \\\\")
    end
    println(raw"\end{tabular}")

    # ---- Diverging bar chart of contributions to ΣᵢAᵢPeffᵢ ----
    # Each simulation is one horizontal bar: negative contributions are stacked leftwards from 0,
    # positive contributions rightwards. Since the total is ≈ 0, both sides should have equal length.
    interfaceColor = RGB(0.6, 0.6, 0.6)   # matches :grey used for interfacial terms elsewhere
    # A periphery: same amber as A bulk, distinguished by diagonal hatching
    peripheryAHatch = Makie.LinePattern(direction = Vec2f(1, 1), width = 2.5f0, tilesize = (8, 8),
                                        linecolor = RGBA(0, 0, 0, 0.9), background_color = exteriorColor)
    components = [
        (name = L"\sum_{i\in A_b} A_iP_{\mathrm{eff},i}^A", idx = 4, color = exteriorColor,  textColor = :black),
        (name = L"\sum_{i\in A_p} A_iP_{\mathrm{eff},i}^A", idx = 5, color = peripheryAHatch, textColor = :black),
        (name = L"\sum_{i\in B} A_iP_{\mathrm{eff},i}^B",   idx = 3, color = interiorColor,  textColor = :black),
        (name = L"\frac{1}{2}\gamma_{AB}L_\mathrm{interface}", idx = 6, color = interfaceColor, textColor = :black),
    ]

    nSims     = length(rows)
    barHeight = 0.6
    maxExtent = maximum(max(sum(max(r[c.idx], 0) for c in components),
                            sum(-min(r[c.idx], 0) for c in components)) for r in rows)

    # Font sizes (figure is shown small, so annotations are enlarged)
    fsAxisLabel = 22; fsTicks = 18; fsLegend = 22
    fsInBar = 16; fsNarrow = 14; fsTotal = 15

    fig = Figure(size = (1000, 90*nSims + 160))
    ax  = Axis(fig[1, 1],
        xlabel = L"Contribution to $\sum_i A_iP_{\mathrm{eff},i}$",
        ylabel = "Simulation",
        yticks = (1:nSims, [string(r[1]) for r in rows]),
        yreversed = true,
        ygridvisible = false,
        xlabelsize = fsAxisLabel, ylabelsize = fsAxisLabel,
        xticklabelsize = fsTicks, yticklabelsize = fsTicks)

    for (simIdx, r) in enumerate(rows)
        posEdge = 0.0
        negEdge = 0.0
        nNarrow = 0
        for c in components
            v = r[c.idx]
            v == 0 && continue
            x0 = v > 0 ? posEdge : negEdge + v
            v > 0 ? (posEdge += v) : (negEdge += v)
            poly!(ax, Rect2f(x0, simIdx - barHeight/2, abs(v), barHeight),
                  color = c.color, strokecolor = :black, strokewidth = 0.5)

            label = @sprintf("%+.3g", v)
            if abs(v) > 0.08*maxExtent
                text!(ax, x0 + abs(v)/2, simIdx; text = label, align = (:center, :center),
                      fontsize = fsInBar, color = c.textColor)
            else
                # Too narrow to label inside: alternate above/below the bar
                nNarrow += 1
                yOff = isodd(nNarrow) ? -(barHeight/2 + 0.15) : (barHeight/2 + 0.15)
                text!(ax, x0 + abs(v)/2, simIdx + yOff; text = label, align = (:center, :center),
                      fontsize = fsNarrow, color = :black)
            end
        end
        # Residual total, to show the cancellation
        scatter!(ax, [r[2]], [simIdx], marker = :diamond, color = :black, markersize = 8)
        text!(ax, posEdge + 0.02*maxExtent, simIdx; text = @sprintf("Σ = %+.2g", r[2]),
              align = (:left, :center), fontsize = fsTotal, color = :black)
    end

    vlines!(ax, [0.0], color = :black, linewidth = 1)
    xlims!(ax, -1.15*maxExtent, 1.4*maxExtent)
    ylims!(ax, nSims + 0.7, 0.3)

    Legend(fig[2, 1],
           [PolyElement(color = c.color, strokecolor = :black, strokewidth = 0.5) for c in components],
           [c.name for c in components],
           orientation = :horizontal, framevisible = false,
           labelsize = fsLegend, patchsize = (30, 20))

    save(datadir("multipleRuns", dateString, "PeffBalanceBars.png"), fig)
    display(fig)

end

if calculateDevBalance


    function tensorSummary(name, M)
        evals, evecs = eigen(Symmetric(M))
        principal = evecs[:, 2]
        θ = atand(principal[2], principal[1])
        println("  $name")
        @printf("    Matrix:       [%+.4g  %+.4g]\n", M[1,1], M[1,2])
        @printf("                  [%+.4g  %+.4g]\n", M[2,1], M[2,2])
        @printf("    Determinant:  %+.4g\n", det(M))
        @printf("    Eigenvalues:  [%+.4g, %+.4g]\n", evals[1], evals[2])
        @printf("    Principal θ:  %+.1f°\n\n", θ)
        return evals[2], θ
    end

    function mfmt(M)
        @sprintf("\$\\begin{pmatrix} %+.3g & %+.3g \\\\ %+.3g & %+.3g \\end{pmatrix}\$",
                 M[1,1], M[1,2], M[2,1], M[2,2])
    end

    # Principal (largest-eigenvalue) axis of a 2×2 symmetric tensor. For a traceless tensor the
    # eigenvalues are ±λ, so this returns λ ≥ 0 and its unit eigenvector (sign is arbitrary: axial).
    function principalAxis(M)
        evals, evecs = eigen(Symmetric(Matrix(M)))
        return evals[2], SVector(evecs[1,2], evecs[2,2])
    end

    # Simulations shown in the interface-orientation figure
    devPlotSims = ["Q", "R", "S", "T"]
    devPlotData = []

    tableRows = []

    println(repeat("-", 75))

    for (simIdx, jld2pathString) in enumerate(jld2pathVec)

        parameterSetLabel = parameterLabelVec[simIdx]

        R        = load(jld2pathString, "R")
        params   = load(jld2pathString, "params")
        matrices = load(jld2pathString, "matrices")

        @unpack nCells, nEdges, Λ_AA, Λ_BB, Λ_AB, γ = params
        @unpack cellAreas, cellPerimeters, cellTensions,
                cellLabels, edgeLabels, edgeLengths, Λs,
                B, B̄, Aᵀ, A, edgeTangents, boundaryEdges,
                cellPositions, cellVertexOrders, edgeMidpoints = matrices

        peripheryCells = unique(getindex.(
            findall(x -> x != 0, @view(B[:, findall(x -> x != 0, boundaryEdges)])), 1))

        I₂ = Matrix(1.0I, 2, 2)

        OP = [edgeTangents[j] * edgeTangents[j]' / edgeLengths[j] for j in 1:nEdges]

        D_A_bulk   = zeros(2,2)
        D_A_periph = zeros(2,2)
        D_B        = zeros(2,2)
        D_total    = zeros(2,2)
        D_cells    = [zeros(2,2) for _ in 1:nCells]   # per-cell deviatoric stress, for the orientation figure

        for i in 1:nCells

            T_eff = cellTensions[i]
            for j in 1:nEdges
                T_eff += 0.5 * (1/cellPerimeters[i]) * B̄[i,j] * Λs[j] * edgeLengths[j]
            end

            Jᵢterms = fill(SMatrix{2,2,Float64}(zeros(2,2)), nEdges)
            for j in 1:nEdges
                Jᵢterms[j] = B̄[i,j] * (cellTensions[i] + 0.5*Λs[j]) * OP[j]
            end
            Jᵢ = sum(Jᵢterms)

            D_total += Jᵢ - 0.5 * cellPerimeters[i] * T_eff * I₂

            edgesOfCell = findall(!iszero, B[i,:])
            OP_i = sum(OP[j] for j in edgesOfCell; init=zero(SMatrix{2,2,Float64}))

            if cellLabels[i] == 0
                T_eff_A = cellTensions[i] * (cellPerimeters[i] + Λ_AA/(2*γ))
                D_i = T_eff_A * (OP_i - 0.5*cellPerimeters[i]*I₂)
                D_cells[i] = D_i
                if i in peripheryCells
                    D_A_periph += D_i
                else
                    D_A_bulk += D_i
                end
            elseif cellLabels[i] == 1
                T_eff_B = cellTensions[i] * (cellPerimeters[i] + Λ_BB/(2*γ))
                D_cells[i] = T_eff_B * (OP_i - 0.5*cellPerimeters[i]*I₂)
                D_B += D_cells[i]
            end
        end

        intEdges = findall(x -> x == 2, edgeLabels)
        L_int    = sum(edgeLengths[j] for j in intEdges)
        γ_AB     = Λ_AB - (Λ_AA + Λ_BB)/2
        D_int    = γ_AB * (sum(OP[j] for j in intEdges; init=zero(SMatrix{2,2,Float64})) - 0.5*L_int*I₂)

        if parameterSetLabel in devPlotSims
            bCells = findall(==(1), cellLabels)
            # Interface cells: own principal stress axis, and the local interface direction from
            # the principal axis of Σ tⱼtⱼᵀ/lⱼ over that cell's own interface edges
            intEdgeSet = Set(intEdges)
            interfaceCells = unique(getindex.(findall(!iszero, @view(B[:, intEdges])), 1))
            glyphs = map(interfaceCells) do i
                λ, v = principalAxis(D_cells[i])
                G_local = sum(OP[j] for j in findall(!iszero, B[i, :]) if j in intEdgeSet)
                _, w = principalAxis(G_local)
                (cell = i, centre = cellPositions[i], dir = v, λ = λ, interfaceDir = w, label = cellLabels[i])
            end
            push!(devPlotData, (
                label             = parameterSetLabel,
                polygons          = [Point2f.(R[cellVertexOrders[i]]) for i in 1:nCells],
                cellLabels        = copy(cellLabels),
                interfaceSegments = [Point2f(edgeMidpoints[j] .+ s .* 0.5 .* edgeTangents[j])
                                     for j in intEdges for s in (-1, 1)],
                clusterCentre     = sum(cellPositions[bCells]) / length(bCells),
                glyphs            = glyphs,
                cellDiameter      = sqrt(sum(cellAreas)/nCells),
                tensors           = (Ab = D_A_bulk, Ap = D_A_periph, B = D_B, int = D_int),
            ))
        end

        println("\n $parameterSetLabel")
        λ_Ab, θ_Ab = tensorSummary("ΣDᵢ (A bulk)",   D_A_bulk)
        λ_Ap, θ_Ap = tensorSummary("ΣDᵢ (A periph)", D_A_periph)
        λ_B,  θ_B  = tensorSummary("ΣDᵢ (B cells)",  D_B)
        λ_i,  θ_i  = tensorSummary("γ_AB · G_int",   D_int)
        λ_t,  θ_t  = tensorSummary("ΣDᵢ total",      D_total)

        push!(tableRows, (parameterSetLabel,
                  D_A_bulk,   λ_Ab, θ_Ab, det(D_A_bulk),
                  D_A_periph, λ_Ap, θ_Ap, det(D_A_periph),
                  D_B,        λ_B,  θ_B,  det(D_B),
                  D_int,      λ_i,  θ_i,  det(D_int),
                  D_total,    λ_t,  θ_t,  det(D_total)))
    end

    # ---- LaTeX matrix table ----
    println("\n\n% ---- LaTeX matrix table ----")
    println(raw"\begin{table}[]")
    println(raw"\centering\footnotesize")
    println(raw"\resizebox{\textwidth}{!}{")
    println(raw"\begin{tabular}{c|c|c|c|c|c}")
    println(raw"\hline")
    println(raw"Sim & $\sum_{i\in A_b}\mathsf{D}_i^\mathcal{A}$ & $\sum_{i\in A_p}\mathsf{D}_i^\mathcal{A}$ & $\sum_{i\in B}\mathsf{D}_i^\mathcal{B}$ & $\gamma_{\mathcal{A}\mathcal{B}}\mathsf{G}_\mathrm{int}$ & $\sum_i\mathsf{D}_i$ \\ \hline")

    for (label, M_Ab, λ_Ab, θ_Ab, d_Ab, M_Ap, λ_Ap, θ_Ap, d_Ap, M_B, λ_B, θ_B, d_B, M_i, λ_i, θ_i, d_i, M_t, λ_t, θ_t, d_t) in tableRows
        println("$label & $(mfmt(M_Ab)) & $(mfmt(M_Ap)) & $(mfmt(M_B)) & $(mfmt(M_i)) & $(mfmt(M_t)) \\\\[10pt]")
    end

    println(raw"\hline")
    println(raw"\end{tabular}}")
    println(raw"\caption{Raw deviatoric stress tensors for each component.}")
    println(raw"\end{table}")

    # ---- LaTeX eigenvalue/angle table ----
    println("\n\n% ---- LaTeX eigenvalue/angle table ----")
    println(raw"\begin{table}[h]")
    println(raw"\centering\footnotesize")
    println(raw"\begin{tabular}{c|cc|cc|cc|cc|c}")
    println(raw"\hline")
    println(raw"& \multicolumn{2}{c|}{$\sum_{i\in A_b}\mathsf{D}_i^\mathcal{A}$}")
    println(raw"& \multicolumn{2}{c|}{$\sum_{i\in A_p}\mathsf{D}_i^\mathcal{A}$}")
    println(raw"& \multicolumn{2}{c|}{$\sum_{i\in B}\mathsf{D}_i^\mathcal{B}$}")
    println(raw"& \multicolumn{2}{c|}{$\gamma_{\mathcal{A}\mathcal{B}}\mathsf{G}_\mathrm{int}$}")
    println(raw"& $\sum_i\mathsf{D}_i$ \\")
    println(raw"Sim & $|\lambda|$ & $\theta$ (°) & $|\lambda|$ & $\theta$ (°) & $|\lambda|$ & $\theta$ (°) & $|\lambda|$ & $\theta$ (°) & $|\lambda|$ \\ \hline")

    for (label, M_Ab, λ_Ab, θ_Ab, d_Ab, M_Ap, λ_Ap, θ_Ap, d_Ap, M_B, λ_B, θ_B, d_B, M_i, λ_i, θ_i, d_i, M_t, λ_t, θ_t, d_t) in tableRows
        @printf("%s & \$%.4g\$ & \$%+.1f\$ & \$%.4g\$ & \$%+.1f\$ & \$%.4g\$ & \$%+.1f\$ & \$%.4g\$ & \$%+.1f\$ & \$%.4g\$ \\\\\n",
                label,
                abs(λ_Ab), θ_Ab,
                abs(λ_Ap), θ_Ap,
                abs(λ_B),  θ_B,
                abs(λ_i),  θ_i,
                abs(λ_t))
    end

    println(raw"\hline")
    println(raw"\end{tabular}")
    println(raw"\caption{Principal eigenvalue $|\lambda|$ and orientation $\theta$ of each deviatoric stress component, measured from the x-axis.}")
    println(raw"\end{table}")

    # ---- Figure: competing principal stress axes at the A–B interface ----
    # Each tensor is traceless, so its principal axis (eigenvalue +λ) is drawn as a pair of opposite
    # arrows; the axis has no sign, so both directions are drawn.
    # (a) Cell by cell: each cell on the interface carries a black arrow pair along its own principal axis
    #     (length ∝ λᵢ, one scale for all simulations) and is filled by the angle between that axis
    #     and the local interface direction (green = parallel, purple = perpendicular).
    # (b) The same three axes normalised by the largest in that simulation, labelled with
    #     θ ∈ [0°, 180°) from the x-axis, to compare directions. Below: the angle between the A and B
    #     axes and the interface axis (0° = parallel, 90° = perpendicular).
    if !isempty(devPlotData)

        fsTitle = 26; fsLegend = 22; fsPanel = 28; fsAngle = 18; fsDiff = 18
        panelSize = 320   # px per map panel; the figure is sized to fit the panels
        nPlot = length(devPlotData)

        interfaceArrowColor = RGB(0.3, 0.3, 0.3)   # dark grey: the interfacial term (grey in PeffBalance)
        arrowComponents = [
            (key = :int, name = L"\gamma_{AB}\mathrm{G}_\mathrm{int}",   color = interfaceArrowColor, linestyle = :solid),
            (key = :Ab,  name = L"\sum_{i\in A_b}\mathrm{D}_i^A",        color = boundaryAColor,      linestyle = :solid),
            (key = :Ap,  name = L"\sum_{i\in A_p}\mathrm{D}_i^A",        color = boundaryAColor,      linestyle = :dash),
            (key = :B,   name = L"\sum_{i\in B}\mathrm{D}_i^B",          color = boundaryBColor,      linestyle = :solid),
        ]

        faded(c) = RGBA(red(c), green(c), blue(c), 0.4)
        axialθ(v) = mod(atand(v[2], v[1]), 180)               # direction of an axis, in [0°, 180°)
        axialΔ(θ1, θ2) = abs(mod(θ1 - θ2 + 90, 180) - 90)      # angle between two axes, in [0°, 90°]

        # refLength: length of the longest arrow in the panel; shorter arrows get smaller heads
        # so a weak component still reads as an arrow rather than a blob
        function drawAxisPair!(ax, centre, M, scale, color, refLength; arrowsize = 18, linewidth = 4, linestyle = :solid)
            λ, v = principalAxis(M)
            λ > 0 || return
            u = scale * λ .* v
            headScale = clamp(norm(u) / (0.3*refLength), 0.35, 1.0)
            arrows!(ax, fill(Point2f(centre...), 2), [Vec2f(u...), Vec2f((-u)...)],
                    color = color, linewidth = linewidth*headScale, arrowsize = arrowsize*headScale,
                    linestyle = linestyle)
        end

        bbox(d) = (first.(d.interfaceSegments), last.(d.interfaceSegments))

        # Shared scale for (a): the largest λᵢ over all panels ↦ an arrow pair one cell diameter long
        λmaxCells  = maximum(g.λ for d in devPlotData for g in d.glyphs)
        glyphScale = 0.5 * devPlotData[1].cellDiameter / λmaxCells
        alignmentMap = cgrad([RGB(0.45, 0.75, 0.45), RGB(1, 1, 1), RGB(0.65, 0.45, 0.80)])

        circlePts = [Point2f(cos(t), sin(t)) for t in range(0, 2π, length = 200)]

        fig = Figure()

        for (k, d) in enumerate(devPlotData)

            # (a) interface shape with arrows on a shared scale
            axA = Axis(fig[1, k], aspect = DataAspect(), width = panelSize, height = panelSize,
                       title = d.label, titlesize = fsTitle)
            hidedecorations!(axA); hidespines!(axA)
            interfaceSet = Set(g.cell for g in d.glyphs)
            others = [i for i in eachindex(d.polygons) if !(i in interfaceSet)]
            poly!(axA, d.polygons[others],
                  color = [faded(d.cellLabels[i] == 0 ? exteriorColor : interiorColor) for i in others],
                  strokecolor = (:black, 0.2), strokewidth = 0.5)
            poly!(axA, [d.polygons[g.cell] for g in d.glyphs],
                  color = [axialΔ(axialθ(g.dir), axialθ(g.interfaceDir)) for g in d.glyphs],
                  colormap = alignmentMap, colorrange = (0, 90),
                  strokecolor = (:black, 0.5), strokewidth = 0.5)
            linesegments!(axA, d.interfaceSegments, color = :black, linewidth = 2.5)
            for g in d.glyphs
                drawAxisPair!(axA, g.centre, g.λ * g.dir * g.dir', glyphScale, :black,
                              glyphScale * λmaxCells; arrowsize = 9, linewidth = 2.5)
            end
            xs, ys = bbox(d)
            pad = 2.0 * d.cellDiameter
            limits!(axA, minimum(xs) - pad, maximum(xs) + pad, minimum(ys) - pad, maximum(ys) + pad)

            # (b) directions, normalised within this simulation
            axB = Axis(fig[2, k], aspect = DataAspect(), width = 0.8*panelSize, height = 0.8*panelSize)
            hidedecorations!(axB); hidespines!(axB)
            lines!(axB, circlePts, color = (:grey, 0.5), linewidth = 1)
            linesegments!(axB, [Point2f(-1, 0), Point2f(1, 0), Point2f(0, -1), Point2f(0, 1)],
                          color = (:grey, 0.5), linewidth = 1, linestyle = :dot)
            λmax_k = maximum(principalAxis(d.tensors[c.key])[1] for c in arrowComponents)
            θs = Dict{Symbol,Float64}()
            # Interface direction as a full-width band behind everything (direction only), so it
            # stays visible even when the interface term is weak; its arrow on top carries magnitude
            _, vInt = principalAxis(d.tensors[:int])
            lines!(axB, [Point2f((-vInt)...), Point2f(vInt...)],
                   color = (interfaceArrowColor, 0.3), linewidth = 16)
            # Interface term drawn last, thicker and with a white outline, so it sits on top
            for c in sort(arrowComponents, by = c -> c.key == :int)
                λ, v = principalAxis(d.tensors[c.key])
                if c.key == :int
                    drawAxisPair!(axB, Point2f(0, 0), d.tensors[c.key], 1/λmax_k, :white, 1.0;
                                  linewidth = 11, arrowsize = 28)
                    drawAxisPair!(axB, Point2f(0, 0), d.tensors[c.key], 1/λmax_k, c.color, 1.0;
                                  linewidth = 6, arrowsize = 22)
                else
                    drawAxisPair!(axB, Point2f(0, 0), d.tensors[c.key], 1/λmax_k, c.color, 1.0;
                                  linestyle = c.linestyle)
                end
                θs[c.key] = axialθ(v)
                vUp = v[2] >= 0 ? v : -v                        # label the upper-half arrow tip
                # interface label sits on the lower half of its band; others beyond their arrow tip
                labelPos = c.key == :int ? 0.6 .* (-vUp) .+ 0.17 .* SVector(vUp[2], -vUp[1]) :
                                           (max(λ/λmax_k, 0.35) + 0.2) .* vUp
                text!(axB, Point2f(labelPos...);
                      text = @sprintf("%.0f°", θs[c.key]), color = c.color,
                      fontsize = fsAngle, align = (:center, :center))
            end
            limits!(axB, -1.35, 1.35, -1.35, 1.35)

            Label(fig[3, k],
                  @sprintf("A bulk vs interface: %.0f°\nA periph. vs interface: %.0f°\nB vs interface: %.0f°",
                           axialΔ(θs[:Ab], θs[:int]), axialΔ(θs[:Ap], θs[:int]), axialΔ(θs[:B], θs[:int])),
                  fontsize = fsDiff, justification = :center)
        end

        Colorbar(fig[1, nPlot+1], colormap = alignmentMap, colorrange = (0, 90),
                 ticks = ([0, 45, 90], ["0° (parallel)", "45°", "90° (perp.)"]),
                 label = "Cell axis vs interface", labelsize = fsLegend, ticklabelsize = fsLegend - 4,
                 height = panelSize)

        Label(fig[1, 1, TopLeft()], "(a)", fontsize = fsPanel, font = :bold, padding = (0, 10, 10, 0))
        Label(fig[2, 1, TopLeft()], "(b)", fontsize = fsPanel, font = :bold, padding = (0, 10, 10, 0))

        Legend(fig[4, 1:nPlot],
               [[c.key == :int ?
                    [LineElement(color = (interfaceArrowColor, 0.3), linewidth = 16),
                     LineElement(color = c.color, linewidth = 6)] :
                    LineElement(color = c.color, linestyle = c.linestyle, linewidth = 5)
                 for c in arrowComponents];
                LineElement(color = :black, linewidth = 2.5)],
               [[c.name for c in arrowComponents]; "A–B interface"],
               orientation = :horizontal, framevisible = false,
               labelsize = fsLegend, patchsize = (40, 20))

        resize_to_layout!(fig)

        save(datadir("multipleRuns", dateString, "DevStressOrientation.png"), fig)
        display(fig)
    end

end