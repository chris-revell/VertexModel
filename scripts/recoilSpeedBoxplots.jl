# Script to plot histograms of the recoil speed for each edge type. 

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
using Statistics


# Pick the equilibrated system: 
dateString = "26-09-10-10-49-26"

!isdir(datadir("multipleRuns", dateString)) ? mkpath(datadir("multipleRuns", dateString)) : nothing 

parameterLabelVec = ["(O)","(P)","(Q)","(R)","(S)",
                    "(T)",
                    "(U)","(V)","(KRAS V12 TEST 1)"]

jld2pathVec = ["data/multipleRuns/26-09-10-10-49-26/(O)/26-09-12-14-42-03_nCells=1273_Λ_AA=-0.2_Λ_AB=-0.2_Λ_BB=-0.2_β=0.0_γ=0.05/frameData/systemData099.jld2", #(O)
                "data/multipleRuns/26-09-10-10-49-26/(P)/26-09-12-13-53-32_nCells=1273_Λ_AA=-0.1_Λ_AB=-0.2_Λ_BB=-0.25_β=0.0_γ=0.05/frameData/systemData099.jld2",#(P)
                "data/multipleRuns/26-09-10-10-49-26/(Q)/26-09-12-18-25-13_nCells=1273_Λ_AA=-0.1_Λ_AB=-0.2_Λ_BB=-0.3_β=0.0_γ=0.05/frameData/systemData099.jld2",#(Q)
                "data/multipleRuns/26-09-10-10-49-26/(R)/26-09-12-13-39-48_nCells=1273_Λ_AA=-0.15_Λ_AB=-0.2_Λ_BB=-0.3_β=0.0_γ=0.05/frameData/systemData099.jld2",#(R)
                "data/multipleRuns/26-09-10-10-49-26/(S)/26-09-13-03-46-48_nCells=1169_Λ_AA=-0.3_Λ_AB=-0.2_Λ_BB=-0.3_β=0.0_γ=0.05/frameData/systemData099.jld2",#(S)
                "data/multipleRuns/26-09-10-10-49-26/(T)/26-09-12-14-02-50_nCells=1273_Λ_AA=-0.3_Λ_AB=-0.2_Λ_BB=-0.15_β=0.0_γ=0.05/frameData/systemData099.jld2",#(T)
                "data/multipleRuns/26-09-10-10-49-26/(U)/26-09-12-14-08-47_nCells=1273_Λ_AA=-0.3_Λ_AB=-0.2_Λ_BB=-0.1_β=0.0_γ=0.05/frameData/systemData099.jld2",#(U)
                "data/multipleRuns/26-09-10-10-49-26/(V)/26-09-12-13-57-33_nCells=1273_Λ_AA=-0.25_Λ_AB=-0.2_Λ_BB=-0.1_β=0.0_γ=0.05/frameData/systemData099.jld2",
                "data/multipleRuns/26-09-10-10-49-26/(KRAS V12 TEST 1)/26-10-21-09-55-13_nCells=1273_Λ_AA=-0.325_Λ_AB=-0.2_Λ_BB=-0.075_β=0.0_γ=0.05/frameData/systemData072.jld2",]#(V)


set_theme!(figure_padding=1, backgroundcolor=(:white,1.0), font="Helvetica")
fig = Figure(size=(1800,600))

# Initialise figure: 
grid = fig[1,1] = GridLayout()
ax = Axis(grid[1,1],
xticks = (1:length(parameterLabelVec),parameterLabelVec),
xlabel = "Simulation label",
ylabel = "Recoil speed")

AAcolour = RGB(255/255, 178/255, 102/255)
BBcolour = RGB(102/255, 178/255, 255/255)

replotWithNewColourBar = true

# ---- Tension vs recoil speed setup ----
# One scatter panel per simulation (3x3 grid), plus a table of correlation coefficients
tensionFig = Figure(size=(1500,1500))
correlationTable = []
groupSummary = []   # one entry per (simulation, edge type): Λ, mean tension, mean/std recoil speed

# Spearman rank correlation without needing StatsBase (ties are negligible for Float64 data)
rankVec(x) = invperm(sortperm(x))
spearmanCor(x, y) = length(x) < 3 ? NaN : cor(rankVec(x), rankVec(y))
pearsonCor(x, y)  = length(x) < 3 ? NaN : cor(x, y)


for (simInd,parameterLabel) in enumerate(parameterLabelVec)

    matrixData = jld2pathVec[simInd]
    matrices = load(matrixData,"matrices")
    params = load(matrixData,"params")
    R = load(matrixData,"R")

    jld2pathString = datadir("multipleRuns",dateString,parameterLabel,"ablationLoop","ablationData.jld2")
    edgeSpeeds = load(jld2pathString,"edgeSpeeds")
    edgeRotations = load(jld2pathString,"edgeRotations")

    @unpack edgeLabels = matrices

    typeAAspeeds = []
    typeBBspeeds = []
    typeABspeeds = []

    for j in eachindex(edgeLabels)
        if edgeLabels[j] ==0
            push!(typeAAspeeds,edgeSpeeds[j])
        elseif edgeLabels[j]==1
            push!(typeBBspeeds,edgeSpeeds[j])
        elseif edgeLabels[j]==2
            push!(typeABspeeds,edgeSpeeds[j])
        end
    end

    boxplot!(ax, fill(simInd, length(typeAAspeeds)), typeAAspeeds,
            dodge = fill(1, length(typeAAspeeds)), n_dodge = 3, color =AAcolour, width = 0.7)
    boxplot!(ax, fill(simInd, length(typeBBspeeds)), typeBBspeeds,
            dodge = fill(2, length(typeBBspeeds)), n_dodge = 3, color =BBcolour, width = 0.7)
    boxplot!(ax, fill(simInd, length(typeABspeeds)), typeABspeeds,
            dodge = fill(3, length(typeABspeeds)), n_dodge = 3, color =:grey, width = 0.7)

    # ---- Edge tension vs recoil speed ----
    # Total tension on edge j, matching the force law in Model.jl / edgeRecoilLoop.jl:
    # each adjacent cell i contributes cellTensions[i] (+ 0.5*Λs[j] in the quadratic2pops model),
    # so for an interior edge T_j = T_i1 + T_i2 + Λ_j
    @unpack B̄, cellTensions, Λs, boundaryEdges = matrices
    # Split the total edge tension into its two contributions:
    #   cellPart   = Γ₁P₁ + Γ₂P₂  (perimeter tension of the adjacent cells - varies edge to edge)
    #   lambdaPart = Λ_j          (line-tension parameter - constant within an edge type)
    cellPart   = B̄' * cellTensions
    lambdaPart = params.energyModel == "quadratic2pops" ? 0.5 .* vec(sum(B̄, dims=1)) .* Λs : zeros(length(cellPart))
    edgeTensions = cellPart .+ lambdaPart

    # Only interior edges were ablated in edgeRecoilLoop.jl
    interiorEdges = findall(==(0), boundaryEdges)

    tensionAx = Axis(tensionFig[fldmod1(simInd, 3)...],
                    title = parameterLabel,
                    xlabel = "Total edge tension  (Γ₁P₁ + Γ₂P₂ + Λ)",
                    ylabel = "Recoil speed")

    for (label, typeName, colour) in ((0, "AA", AAcolour), (1, "BB", BBcolour), (2, "AB", :grey))
        js = filter(j -> edgeLabels[j] == label, interiorEdges)
        isempty(js) && continue
        T = edgeTensions[js]
        v = edgeSpeeds[js]
        scatter!(tensionAx, T, v; color = (colour, 0.6), markersize = 5, label = typeName)
        # Within a type Λ is constant, so correlating with T here is the same as correlating with cellPart
        push!(correlationTable, (sim = parameterLabel, type = typeName, n = length(js),
                                 meanTension = mean(T), meanSpeed = mean(v),
                                 pearson = pearsonCor(T, v), spearman = spearmanCor(T, v),
                                 spearmanΛ = NaN, spearmanCell = spearmanCor(cellPart[js], v)))
        push!(groupSummary, (simInd = simInd, sim = parameterLabel, type = typeName, colour = colour,
                             Λ = mean(Λs[js]), meanTension = mean(T), meanCellPart = mean(cellPart[js]),
                             meanSpeed = mean(v), stdSpeed = std(v)))
    end

    # Correlation over all interior edges pooled together - here Λ does vary (between types),
    # so we can compare how much of the speed ordering each contribution explains
    v_all = edgeSpeeds[interiorEdges]
    T_all = edgeTensions[interiorEdges]
    push!(correlationTable, (sim = parameterLabel, type = "all", n = length(interiorEdges),
                             meanTension = mean(T_all), meanSpeed = mean(v_all),
                             pearson = pearsonCor(T_all, v_all), spearman = spearmanCor(T_all, v_all),
                             spearmanΛ = spearmanCor(lambdaPart[interiorEdges], v_all),
                             spearmanCell = spearmanCor(cellPart[interiorEdges], v_all)))
    simInd == 1 && axislegend(tensionAx, position = :lt)

    jldsave(datadir("multipleRuns", dateString, parameterLabel, "ablationLoop", "edgeTensions.jld2");
            edgeTensions, cellPart, lambdaPart)

    if replotWithNewColourBar

        @unpack nEdges = params 
        @unpack A, boundaryEdges = matrices

        set_theme!(figure_padding=1, backgroundcolor=(:white,1.0), font="Helvetica")
        edgeAblationFig = Figure(size=(1200,600))
        grid = edgeAblationFig[1,1] = GridLayout()
        rotationAx = Axis(grid[1,1],aspect=DataAspect())
        speedAx = Axis(grid[1,2],aspect=DataAspect())

        hidedecorations!(rotationAx)
        hidedecorations!(speedAx)
        hidespines!(rotationAx)
        hidespines!(speedAx)

        cmapRotation = cgrad([
                RGB(0.0, 0.0, 1.0),    # blue
                RGB(1.0, 1.0, 1.0),   # white, zero
                RGB(1.0, 0.0, 0.0)   # red
            ], 256)
        climsRotation = (-maximum(abs.(edgeRotations)), maximum(abs.(edgeRotations)))
        # Colour bar exclusing exterior vertices 

        cmapSpeed = cgrad([
                :magenta,
                RGB(0.15, 0.15, 0.15),
                :cyan
            ])
        # climsSpeed = (minimum(edgeSpeeds), maximum(edgeSpeeds))
        nonzeroSpeeds = filter(!iszero, edgeSpeeds)
        climsSpeed = (minimum(nonzeroSpeeds), maximum(nonzeroSpeeds))

        nanPt = Point2f(NaN, NaN)
        edgeVectors = fill((nanPt, nanPt), nEdges)   # length nEdges, all "empty" segments

        for j in 1:nEdges
            boundaryEdges[j] == 1 && continue         # stays NaN, so it isn't drawn
            verts = findall(!=(0), @view A[j, :])
            edgeVectors[j] = (Point2f(R[verts[1]]), Point2f(R[verts[2]]))
        end

        pts = [p for seg in edgeVectors for p in seg if !isnan(p[1])]
        xs = [p[1] for p in pts]
        ys = [p[2] for p in pts]

        xlims!(rotationAx, minimum(xs), maximum(xs))
        ylims!(rotationAx, minimum(ys), maximum(ys))
        xlims!(speedAx, minimum(xs), maximum(xs))
        ylims!(speedAx, minimum(ys), maximum(ys))


        linesegments!(rotationAx, edgeVectors; color = edgeRotations,colorrange = climsRotation, colormap = cmapRotation, linewidth=3)
        linesegments!(speedAx, edgeVectors; color = edgeSpeeds,colorrange = climsSpeed, colormap = cmapSpeed, linewidth=3)

        colourBarFig = Figure(size=(1200,600))
        colourBarGrid = colourBarFig[1,1] = GridLayout()

        cbarRotation = Colorbar(colourBarGrid[2,1],colormap = cmapRotation, colorrange=climsRotation, label="Edge rotation", width=20,height=Relative(0.6))
        cbarSpeed = Colorbar(colourBarGrid[2,2],colormap = cmapSpeed, colorrange=climsSpeed, label="Edge Speed", width=20,height=Relative(0.6))

        println("reaches here on round $parameterLabel")

        save(datadir("multipleRuns", dateString, parameterLabel,"ablationLoop", "colourBar.png"),colourBarFig)
        save(datadir("multipleRuns", dateString, parameterLabel,"ablationLoop", "ablationFigure.png"),edgeAblationFig)
    end

end

save(datadir("multipleRuns", dateString,"recoilSpeedBoxPlot.png"),fig)

# ---- Tension vs recoil speed output ----
save(datadir("multipleRuns", dateString, "tensionVsRecoilSpeed.png"), tensionFig)

@printf("%-20s %-5s %6s %12s %12s %9s %9s %11s %11s\n",
        "sim", "type", "n", "mean T", "mean speed", "Pearson", "Spearman", "Spearman Λ", "Spearman ΓP")
for row in correlationTable
    @printf("%-20s %-5s %6d %12.4f %12.4f %9.3f %9.3f %11.3f %11.3f\n",
            row.sim, row.type, row.n, row.meanTension, row.meanSpeed, row.pearson, row.spearman,
            row.spearmanΛ, row.spearmanCell)
end
jldsave(datadir("multipleRuns", dateString, "tensionRecoilCorrelations.jld2"); correlationTable, groupSummary)

# ---- Λ alone vs total edge tension as predictors of recoil speed ----
# (a) between simulations: mean recoil speed for each (sim, type) against Λ for that type
# (b) same points against the mean total edge tension
# (c) within each simulation: Spearman ρ of recoil speed with Λ alone vs with total tension (all interior edges)
set_theme!(figure_padding=10, backgroundcolor=(:white,1.0), font="Helvetica")
decompFig = Figure(size=(1800,600))

axΛ = Axis(decompFig[1,1], xlabel = "Λ (line-tension parameter)", ylabel = "Mean recoil speed",
           title = "(a) Recoil speed vs Λ")
axT = Axis(decompFig[1,2], xlabel = "Mean total edge tension  (Γ₁P₁ + Γ₂P₂ + Λ)", ylabel = "Mean recoil speed",
           title = "(b) Recoil speed vs total tension")
for (typeName, colour) in (("AA", AAcolour), ("BB", BBcolour), ("AB", :grey))
    rows = filter(r -> r.type == typeName, groupSummary)
    isempty(rows) && continue
    Λx = [r.Λ for r in rows];  Tx = [r.meanTension for r in rows]
    vy = [r.meanSpeed for r in rows];  σy = [r.stdSpeed for r in rows]
    errorbars!(axΛ, Λx, vy, σy; color = :black, whiskerwidth = 6)
    scatter!(axΛ, Λx, vy; color = colour, strokecolor = :black, strokewidth = 1, markersize = 14, label = typeName)
    errorbars!(axT, Tx, vy, σy; color = :black, whiskerwidth = 6)
    scatter!(axT, Tx, vy; color = colour, strokecolor = :black, strokewidth = 1, markersize = 14, label = typeName)
end
axislegend(axΛ, position = :lt)

# Between-simulation correlation over all (sim, type) groups
groupΛ = [r.Λ for r in groupSummary]
groupT = [r.meanTension for r in groupSummary]
groupV = [r.meanSpeed for r in groupSummary]
ρΛ_groups = spearmanCor(groupΛ, groupV)
ρT_groups = spearmanCor(groupT, groupV)
text!(axΛ, 0.98, 0.02; text = @sprintf("ρ = %.2f", ρΛ_groups), space = :relative, align = (:right, :bottom))
text!(axT, 0.98, 0.02; text = @sprintf("ρ = %.2f", ρT_groups), space = :relative, align = (:right, :bottom))

allRows = filter(r -> r.type == "all", correlationTable)
axρ = Axis(decompFig[1,3], xticks = (1:length(allRows), [r.sim for r in allRows]), xticklabelrotation = π/4,
           ylabel = "Spearman ρ with recoil speed", title = "(c) Within-simulation correlation")
barplot!(axρ, vcat(1:length(allRows), 1:length(allRows)),
         vcat([r.spearmanΛ for r in allRows], [r.spearman for r in allRows]);
         dodge = vcat(fill(1, length(allRows)), fill(2, length(allRows))),
         color = vcat(fill(:darkorange, length(allRows)), fill(:purple, length(allRows))))
hlines!(axρ, [0.0]; color = :black, linewidth = 1)
ylims!(axρ, -1, 1)
Legend(decompFig[1,4], [PolyElement(color = :darkorange), PolyElement(color = :purple)],
       ["Λ only", "Total tension"])

save(datadir("multipleRuns", dateString, "lambdaVsTotalTension.png"), decompFig)
@printf("\nBetween-simulation Spearman ρ (mean speed per sim×type): vs Λ = %.3f, vs total tension = %.3f\n",
        ρΛ_groups, ρT_groups)