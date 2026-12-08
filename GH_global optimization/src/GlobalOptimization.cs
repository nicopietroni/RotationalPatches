// r "lib/Plankton.dll"
// r "lib/PlanktonGh.dll"
// r "lib/AutoDiff.dll"
// r "lib/alglib400gpl_net2.dll"
// r "lib/MathNet.Numerics.dll"

using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using AutoDiff;
using Grasshopper.Kernel;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using Plankton;
using PlanktonGh;
using Rhino.Geometry;

/// <summary>
/// Grasshopper C# script component.
///
/// Fits a network of rotational patches to a target mesh. Each patch is a cubic B-spline profile
/// swept along a circular arc. The fit is followed by panelization of the patches and a local
/// Laplacian smoothing of the stitched panel mesh. Optimization and smoothing can be alternated.
///
/// Each patch is encoded by <c>iNumCtrlPts</c> profile control points followed by three points
/// on the arc (start, middle, end). Patch edge 0 is the arc and edge 3 is the profile.
///
/// The component's text output reports the value of every objective term after each optimization.
/// </summary>
public class Script_Instance : GH_ScriptInstance
{
    private void RunScript(
        Mesh iTarMesh,
        List<Brep> iPatches,
        List<Mesh> iOriMeshes,
        int iSampleDensity,
        int iNumCtrlPts,
        double iweight_closeness,
        double iweight_boundary,
        Plane isymPlane,
        double iweight_sym,
        double iweight_closeGaps,
        bool iConsiderOriginalLayout,
        double iweight_T_smoothness,
        double iweight_N_smoothness,
        double iweight_BS_smoothness,
        double iweight_coplanar,
        double iPanelLength,
        bool iDoSmoothing,
        double iSmoothThre,
        int smoothOptIterNum,
        ref object oBreps,
        ref object oArcs,
        ref object oTessellation,
        ref object oPanelColors,
        ref object oCompleteMesh,
        ref object oSmoothedMesh,
        ref object oMeshColors)
    {
        if (iSampleDensity < 1 || iNumCtrlPts < 4 || !(iPanelLength > 0))
            throw new ArgumentException("Use at least one sample interval, four cubic profile control points and a positive panel length.");
        if (iTarMesh == null || !iTarMesh.IsValid || iTarMesh.Faces.Count == 0)
            throw new ArgumentException("Provide a valid target mesh with faces.");
        if (iPatches == null || iOriMeshes == null || iPatches.Count == 0 || iPatches.Count != iOriMeshes.Count)
            throw new ArgumentException("The fitted patches and original mesh regions must have the same count and order.");
        if (iPatches.Any(patch => patch == null || !patch.IsValid || patch.Edges.Count < 4 || patch.Vertices.Count < 4)
            || iOriMeshes.Any(mesh => mesh == null || !mesh.IsValid || mesh.Faces.Count == 0))
            throw new ArgumentException("Supply four-sided fitted patches and valid original mesh regions.");
        if (iweight_sym > 0 && !isymPlane.IsValid)
            throw new ArgumentException("A positive symmetry weight requires a valid symmetry plane.");
        if (!Rhino.RhinoMath.IsValidDouble(iPanelLength) || !Rhino.RhinoMath.IsValidDouble(iSmoothThre) || iSmoothThre < 0 || smoothOptIterNum < 0)
            throw new ArgumentException("Panel length and smoothing threshold must be finite. The threshold and iteration count must be nonnegative.");
        var allWeights = new[] { iweight_closeness, iweight_boundary, iweight_sym, iweight_closeGaps, iweight_T_smoothness,
            iweight_N_smoothness, iweight_BS_smoothness, iweight_coplanar };
        if (allWeights.Any(weight => !Rhino.RhinoMath.IsValidDouble(weight) || weight < 0))
            throw new ArgumentException("Optimization weights must be finite and nonnegative.");

        targetMesh = iTarMesh;
        patchCount = iPatches.Count;
        sampleDensity = iSampleDensity;
        profileControlCount = iNumCtrlPts;
        useOriginalLayout = iConsiderOriginalLayout;
        symPlane = isymPlane;
        doSmoothing = iDoSmoothing;
        smoothThreshold = iSmoothThre * iPanelLength;

        weightCloseness = iweight_closeness;
        weightBoundary = iweight_boundary;
        weightSymmetry = iweight_sym;
        weightGap = iweight_closeGaps;
        weightTangent = iweight_T_smoothness;
        weightNormal = iweight_N_smoothness;
        weightFairness = iweight_BS_smoothness;
        weightCoplanarity = iweight_coplanar;

        // Match the corners and sides of every patch with those of its original mesh region.
        patchCorners = new Point3d[patchCount, 4];
        patchBoundaries = new Curve[patchCount, 4];
        for (int p = 0; p < patchCount; p++)
        {
            Point3d[] corners;
            Curve[] sides;
            AlignMeshBoundaries(iPatches[p], iOriMeshes[p], out corners, out sides);
            for (int e = 0; e < 4; e++)
            {
                patchCorners[p, e] = corners[e];
                patchBoundaries[p, e] = sides[e];
                patchBoundaries[p, e].Domain = new Interval(0, 1);
            }
        }

        meshBoundaries = GetMeshBoundaries(targetMesh);
        BuildConnectivity();

        var controls = new List<Point3d>();
        foreach (Brep patch in iPatches)
            controls.AddRange(GetProfileAndArcControls(patch.Edges[0].ToNurbsCurve(), patch.Edges[3].ToNurbsCurve()));

        Print("Initial fit: " + OptimizePatchNetwork(ref controls));

        // Subdivision counts are shared along each patch strip and fixed after the first fit.
        Brep[] breps = ReconstructPatches(controls);
        UpdateStripSubdivisions(breps, iPanelLength);
        SnapTJunctionParameters();

        List<int> panelColors;
        List<int> meshColors;
        Mesh smoothedMesh;
        List<Surface> panels = TessellatePatches(breps, out panelColors);
        Mesh completeMesh = BuildPanelMesh(breps, out smoothedMesh, out meshColors);

        // Alternate between fitting the patches to the smoothed mesh and smoothing the new panel mesh.
        for (int iter = 1; iter <= smoothOptIterNum; iter++)
        {
            targetMesh = smoothedMesh;
            meshBoundaries = GetMeshBoundaries(targetMesh);

            Print("Refinement " + iter + ": " + OptimizePatchNetwork(ref controls));

            breps = ReconstructPatches(controls);
            panels = TessellatePatches(breps, out panelColors);
            completeMesh = BuildPanelMesh(breps, out smoothedMesh, out meshColors);
        }

        oBreps = breps;
        oArcs = breps.Select(brep => (Curve)brep.Edges[0].ToNurbsCurve()).ToArray();
        oTessellation = panels;
        oPanelColors = panelColors;
        oCompleteMesh = completeMesh;
        oSmoothedMesh = smoothedMesh;
        oMeshColors = meshColors;
    }

    #region Fields and constants

    private const int MaxOptimizationIterations = 1000;
    private const int MaxStripLength = 100;
    private const int ReversedFlag = 100;               // added to a neighbour edge index when the shared edges run in opposite directions
    private const double PointTolerance = 1e-3;
    private const double AdjacencyTolerance = 1 / 35.0;
    private const double TJunctionTolerance = 1e-1;
    private const double VertexMergeTolerance = 1e-4;

    private static readonly Func<Term, Term> Acos = UnaryFunc.Factory(
        a => Math.Acos(Math.Max(-1 + 1e-15, Math.Min(a, 1 - 1e-15))),
        a => -1.0 / Math.Sqrt(Math.Max(1 - a * a, 1e-15)));
    private static readonly Func<Term, Term> Sin = UnaryFunc.Factory(Math.Sin, Math.Cos);
    private static readonly Func<Term, Term> Cos = UnaryFunc.Factory(Math.Cos, a => -Math.Sin(a));

    private Mesh targetMesh;
    private Curve[] meshBoundaries;
    private Plane symPlane;
    private bool useOriginalLayout;
    private bool doSmoothing;
    private double smoothThreshold;

    private int patchCount;
    private int sampleDensity;
    private int profileControlCount;

    private double weightCloseness;
    private double weightBoundary;
    private double weightSymmetry;
    private double weightGap;
    private double weightTangent;
    private double weightNormal;
    private double weightFairness;
    private double weightCoplanarity;

    private Point3d[,] patchCorners;
    private Curve[,] patchBoundaries;
    private PatchAdjacency[] adjacency;

    private ICompiledTerm closenessTerm;
    private ICompiledTerm gapTerm;
    private ICompiledTerm tangentTerm;
    private ICompiledTerm normalTerm;
    private ICompiledTerm fairnessTerm;
    private ICompiledTerm coplanarityTerm;
    private ObjectiveTerms lastObjective;

    private int ControlsPerPatch { get { return profileControlCount + 3; } }
    private int VariablesPerPatch { get { return ControlsPerPatch * 3; } }

    private static int EdgeIndex(int edgeCode) { return edgeCode % ReversedFlag; }
    private static bool IsReversed(int edgeCode) { return edgeCode >= ReversedFlag; }

    /// <summary>Neighbourhood of one patch. Every array is indexed by the patch edge (0-3).</summary>
    private sealed class PatchAdjacency
    {
        // Adjacent patch per edge, -1 on an open edge. A long edge of a T-junction has two entries:
        // the neighbour at the start of the edge first, the neighbour at its end second.
        public readonly List<int>[] Neighbour = new List<int>[4];
        // Matching edge on each neighbour; ReversedFlag is added when the edges run in opposite directions.
        public readonly List<int>[] NeighbourEdge = new List<int>[4];
        // True when the edge was matched from the neighbour's side. Shared-edge terms are evaluated once, from the other side.
        public readonly bool[] IsAttached = new bool[4];
        // Paired (u, v) samples on this edge and on the neighbour edge.
        public readonly Tuple<double, double>[][] EdgeUV = new Tuple<double, double>[4][];
        public readonly Tuple<double, double>[][] NeighbourUV = new Tuple<double, double>[4][];
        public readonly double[] Subdivisions = new double[4];
        // Number of patch corners meeting at each corner: 1 open corner, 2 boundary or T-junction, 3+ interior.
        public readonly double[] Valence = new double[4];

        public PatchAdjacency()
        {
            for (int e = 0; e < 4; e++)
            {
                Neighbour[e] = new List<int> { -1 };
                NeighbourEdge[e] = new List<int> { -1 };
                EdgeUV[e] = new Tuple<double, double>[0];
                NeighbourUV[e] = new Tuple<double, double>[0];
            }
        }
    }

    private sealed class ObjectiveTerms
    {
        public double Closeness, Gap, Tangent, Normal, Fairness, Coplanarity, Total;

        public override string ToString()
        {
            return string.Format(CultureInfo.InvariantCulture,
                "E_total = {0:F6}; E_close = {1:F6}; E_gap = {2:F6}; E_tangent = {3:F6}; E_normal = {4:F6}; E_fair = {5:F6}; E_coplanar = {6:F6}",
                Total, Closeness, Gap, Tangent, Normal, Fairness, Coplanarity);
        }
    }

    #endregion

    #region Patch and mesh-region correspondence

    private static double DocumentTolerance
    {
        get { return Rhino.RhinoDoc.ActiveDoc != null ? Rhino.RhinoDoc.ActiveDoc.ModelAbsoluteTolerance : 0.001; }
    }

    private static Curve[] GetMeshBoundaries(Mesh mesh)
    {
        Polyline[] nakedEdges = mesh.GetNakedEdges();
        if (nakedEdges == null || nakedEdges.Length == 0)
            return new Curve[0];
        return Curve.JoinCurves(nakedEdges.Select(edge => (Curve)edge.ToNurbsCurve()), DocumentTolerance);
    }

    /// <summary>Splits the outer boundary of a mesh region at its four sharpest turns.</summary>
    private static List<Curve> SplitMeshBoundary(Mesh mesh)
    {
        Polyline[] nakedEdges = mesh.GetNakedEdges();
        if (nakedEdges == null || nakedEdges.Length == 0)
            throw new ArgumentException("Each input region needs a four-sided outer boundary.");

        Curve[] joined = Curve.JoinCurves(nakedEdges.Select(pl => (Curve)pl.ToNurbsCurve()), DocumentTolerance);
        if (joined.Length == 0)
            throw new ArgumentException("The mesh boundary could not be joined.");
        Curve boundary = joined[0];

        Polyline polyline;
        if (!boundary.TryGetPolyline(out polyline) || polyline.Count < 5)
            throw new ArgumentException("A mesh patch needs at least four distinct boundary vertices.");
        polyline.RemoveAt(0);
        int count = polyline.Count;

        var turningAngles = new List<double>();
        for (int i = 0; i < count; i++)
        {
            Vector3d incoming = polyline[i] - polyline[(i + count - 1) % count];
            Vector3d outgoing = polyline[(i + 1) % count] - polyline[i];
            incoming.Unitize();
            outgoing.Unitize();
            turningAngles.Add(Vector3d.VectorAngle(incoming, outgoing));
        }

        List<int> order = Enumerable.Range(0, count).ToList();
        order.Sort((a, b) => turningAngles[b].CompareTo(turningAngles[a]));

        var splitParameters = new List<double>();
        foreach (int corner in order.Take(4))
        {
            double t;
            boundary.ClosestPoint(polyline[corner], out t);
            splitParameters.Add(t);
        }

        Curve[] sides = boundary.Split(splitParameters);
        if (sides == null || sides.Length < 4)
            throw new ArgumentException("The mesh region could not be split into four sides.");
        return sides.ToList();
    }

    /// <summary>
    /// Orders the corners and sides of a mesh region to match the vertex order of the fitted patch,
    /// allowing for a flipped orientation. Each side starts at the corner with the same index.
    /// </summary>
    private static void AlignMeshBoundaries(Brep patch, Mesh region, out Point3d[] corners, out Curve[] sides)
    {
        List<Curve> regionSides = SplitMeshBoundary(region);
        Point3d[] regionCorners = regionSides.Take(4).Select(side => side.PointAtStart).ToArray();
        Point3d[] reversedCorners = regionCorners.Reverse().ToArray();
        Curve[] reversedSides = regionSides.Take(4).Reverse().ToArray();

        int bestShift = -1;
        bool bestIsReversed = false;
        double bestCost = double.PositiveInfinity;
        for (int shift = 0; shift < 4; shift++)
        {
            double cost = CornerMatchCost(patch, regionCorners, shift);
            if (cost < bestCost)
            {
                bestCost = cost;
                bestShift = shift;
                bestIsReversed = false;
            }

            cost = CornerMatchCost(patch, reversedCorners, shift);
            if (cost < bestCost)
            {
                bestCost = cost;
                bestShift = shift;
                bestIsReversed = true;
            }
        }

        corners = new Point3d[4];
        sides = new Curve[4];
        for (int i = 0; i < 4; i++)
        {
            if (bestIsReversed)
            {
                corners[i] = reversedCorners[(i + bestShift) % 4];
                sides[i] = reversedSides[(i + bestShift + 1) % 4];
            }
            else
            {
                corners[i] = regionCorners[(i + bestShift) % 4];
                sides[i] = regionSides[(i + bestShift) % 4];
            }
        }

        for (int i = 0; i < 4; i++)
        {
            if (sides[i].PointAtStart.DistanceTo(corners[i]) > PointTolerance)
                sides[i].Reverse();
        }
    }

    private static double CornerMatchCost(Brep patch, Point3d[] regionCorners, int shift)
    {
        double cost = 0;
        for (int j = 0; j < 4; j++)
            cost += patch.Vertices[j].Location.DistanceToSquared(regionCorners[(j + shift) % 4]);
        return cost;
    }

    #endregion

    #region Patch connectivity

    private void BuildConnectivity()
    {
        adjacency = new PatchAdjacency[patchCount];
        for (int p = 0; p < patchCount; p++)
            adjacency[p] = new PatchAdjacency();

        for (int p = 0; p < patchCount; p++)
            for (int e = 0; e < 4; e++)
                FindEdgeNeighbour(p, e);

        // Edges matched from the neighbour's side inherit the reversed-orientation flag.
        for (int p = 0; p < patchCount; p++)
        {
            for (int e = 0; e < 4; e++)
            {
                if (!adjacency[p].IsAttached[e])
                    continue;
                for (int slot = 0; slot < Math.Min(2, adjacency[p].Neighbour[e].Count); slot++)
                {
                    int neighbour = adjacency[p].Neighbour[e][slot];
                    int neighbourEdge = adjacency[p].NeighbourEdge[e][slot];
                    if (neighbour < 0)
                        continue;
                    if (IsReversed(adjacency[neighbour].NeighbourEdge[EdgeIndex(neighbourEdge)][0]))
                        adjacency[p].NeighbourEdge[e][slot] += ReversedFlag;
                }
            }
        }

        for (int p = 0; p < patchCount; p++)
        {
            for (int c = 0; c < 4; c++)
            {
                int valence = 0;
                for (int q = 0; q < patchCount; q++)
                    for (int d = 0; d < 4; d++)
                        if (patchCorners[q, d].DistanceTo(patchCorners[p, c]) < PointTolerance)
                            valence++;
                adjacency[p].Valence[c] = valence;
            }
        }
    }

    /// <summary>
    /// Finds the patch edge that contains both ends and the midpoint of the given edge. This also
    /// handles a short edge lying on a longer edge (T-junction).
    /// </summary>
    private void FindEdgeNeighbour(int face, int edge)
    {
        PatchAdjacency adj = adjacency[face];
        if (adj.IsAttached[edge])
            return;

        adj.EdgeUV[edge] = EdgeParameters(edge, 0, 1);

        Point3d start = patchCorners[face, edge];
        Point3d end = patchCorners[face, (edge + 1) % 4];
        Point3d mid = patchBoundaries[face, edge].PointAtNormalizedLength(0.5);

        for (int other = 0; other < patchCount; other++)
        {
            if (other == face)
                continue;
            for (int otherEdge = 0; otherEdge < 4; otherEdge++)
            {
                Curve side = patchBoundaries[other, otherEdge];
                Polyline sidePolyline;
                side.TryGetPolyline(out sidePolyline);
                if (!IsNear(sidePolyline.ClosestPoint(start), start, AdjacencyTolerance)
                    || !IsNear(sidePolyline.ClosestPoint(end), end, AdjacencyTolerance)
                    || !IsNear(sidePolyline.ClosestPoint(mid), mid, AdjacencyTolerance))
                    continue;

                adj.Neighbour[edge][0] = other;
                adj.NeighbourEdge[edge][0] = otherEdge;
                RecordOnNeighbour(face, edge, other, otherEdge, start, end);
                AssignNeighbourUV(face, edge, other, otherEdge, start, end);
                return;
            }
        }
    }

    private void RecordOnNeighbour(int face, int edge, int other, int otherEdge, Point3d start, Point3d end)
    {
        PatchAdjacency neighbour = adjacency[other];
        neighbour.IsAttached[otherEdge] = true;

        Curve side = patchBoundaries[other, otherEdge];
        Point3d sideStart = side.PointAtStart;
        Point3d sideEnd = side.PointAtEnd;
        const double tol = AdjacencyTolerance;

        bool touchesSideStart = (IsNear(sideStart, start, tol) && IsFar(sideEnd, end, tol))
            || (IsFar(sideEnd, start, tol) && IsNear(sideStart, end, tol));
        bool touchesSideEnd = (IsFar(sideStart, end, tol) && IsNear(sideEnd, start, tol))
            || (IsNear(sideEnd, end, tol) && IsFar(sideStart, start, tol));

        int slot = (!touchesSideStart && touchesSideEnd) ? 1 : 0;
        while (neighbour.Neighbour[otherEdge].Count <= slot)
        {
            neighbour.Neighbour[otherEdge].Add(-1);
            neighbour.NeighbourEdge[otherEdge].Add(-1);
        }
        neighbour.Neighbour[otherEdge][slot] = face;
        neighbour.NeighbourEdge[otherEdge][slot] = edge;
    }

    private void AssignNeighbourUV(int face, int edge, int other, int otherEdge, Point3d start, Point3d end)
    {
        Point3d otherStart = patchCorners[other, otherEdge];
        Point3d otherEnd = patchCorners[other, (otherEdge + 1) % 4];
        Curve side = patchBoundaries[other, otherEdge];
        const double tol = AdjacencyTolerance;

        Tuple<double, double>[] uv;
        bool reversed = false;
        double t;
        if (IsNear(otherStart, start, tol) && IsNear(otherEnd, end, tol))
        {
            uv = EdgeParameters(otherEdge, 0, 1);
        }
        else if (IsNear(otherStart, end, tol) && IsNear(otherEnd, start, tol))
        {
            uv = EdgeParameters(otherEdge, 0, 1).Reverse().ToArray();
            reversed = true;
        }
        else if (IsNear(otherStart, start, tol) && IsFar(otherEnd, end, tol))
        {
            side.ClosestPoint(end, out t);
            uv = EdgeParameters(otherEdge, 0, t);
        }
        else if (IsFar(otherStart, start, tol) && IsNear(otherEnd, end, tol))
        {
            side.ClosestPoint(start, out t);
            uv = EdgeParameters(otherEdge, t, 1);
        }
        else if (IsNear(otherStart, end, tol) && IsFar(otherEnd, start, tol))
        {
            side.ClosestPoint(start, out t);
            uv = EdgeParameters(otherEdge, 0, t).Reverse().ToArray();
            reversed = true;
        }
        else if (IsFar(otherStart, end, tol) && IsNear(otherEnd, start, tol))
        {
            side.ClosestPoint(end, out t);
            uv = EdgeParameters(otherEdge, t, 1).Reverse().ToArray();
            reversed = true;
        }
        else
        {
            return;
        }

        adjacency[face].NeighbourUV[edge] = uv;
        if (reversed)
            adjacency[face].NeighbourEdge[edge][0] += ReversedFlag;
    }

    /// <summary>
    /// After subdivision counts are known, moves the samples of every short T-junction edge onto
    /// the panel vertices of the long edge it lies on.
    /// </summary>
    private void SnapTJunctionParameters()
    {
        for (int face = 0; face < patchCount; face++)
        {
            for (int edge = 0; edge < 4; edge++)
            {
                PatchAdjacency adj = adjacency[face];
                if (adj.IsAttached[edge] || adj.Neighbour[edge][0] < 0)
                    continue;

                int longFace = adj.Neighbour[edge][0];
                int longEdge = EdgeIndex(adj.NeighbourEdge[edge][0]);
                PatchAdjacency longAdj = adjacency[longFace];
                if (longAdj.Neighbour[longEdge].Count < 2)
                    continue;

                int firstFace = longAdj.Neighbour[longEdge][0];
                int firstEdge = EdgeIndex(longAdj.NeighbourEdge[longEdge][0]);
                double t = adjacency[firstFace].Subdivisions[firstEdge] / longAdj.Subdivisions[longEdge];

                Point3d start = patchCorners[face, edge];
                Point3d end = patchCorners[face, (edge + 1) % 4];
                Point3d longStart = patchCorners[longFace, longEdge];
                Point3d longEnd = patchCorners[longFace, (longEdge + 1) % 4];
                const double tol = TJunctionTolerance;

                if (IsNear(longStart, start, tol) && IsFar(longEnd, end, tol))
                    adj.NeighbourUV[edge] = EdgeParameters(longEdge, 0, t);
                else if (IsFar(longStart, start, tol) && IsNear(longEnd, end, tol))
                    adj.NeighbourUV[edge] = EdgeParameters(longEdge, t, 1);
                else if (IsNear(longStart, end, tol) && IsFar(longEnd, start, tol))
                    adj.NeighbourUV[edge] = EdgeParameters(longEdge, 0, t).Reverse().ToArray();
                else if (IsFar(longStart, end, tol) && IsNear(longEnd, start, tol))
                    adj.NeighbourUV[edge] = EdgeParameters(longEdge, t, 1).Reverse().ToArray();
            }
        }
    }

    /// <summary>
    /// Evenly spaced (u, v) samples on a patch edge, from edge parameter t0 to t1. Edges run
    /// counter-clockwise: 0 is v = 0, 1 is u = 1, 2 is v = 1 and 3 is u = 0.
    /// </summary>
    private Tuple<double, double>[] EdgeParameters(int edge, double t0, double t1)
    {
        var uv = new Tuple<double, double>[sampleDensity + 1];
        for (int i = 0; i <= sampleDensity; i++)
        {
            double s = t0 + (t1 - t0) * i / sampleDensity;
            switch (edge)
            {
                case 0: uv[i] = Tuple.Create(s, 0.0); break;
                case 1: uv[i] = Tuple.Create(1.0, s); break;
                case 2: uv[i] = Tuple.Create(1 - s, 1.0); break;
                default: uv[i] = Tuple.Create(0.0, 1 - s); break;
            }
        }
        return uv;
    }

    private static bool IsNear(Point3d a, Point3d b, double tolerance) { return a.DistanceTo(b) < tolerance; }
    private static bool IsFar(Point3d a, Point3d b, double tolerance) { return a.DistanceTo(b) > tolerance; }

    private bool IsLongEdge(int patch, int edge) { return adjacency[patch].Neighbour[edge].Count > 1; }

    #endregion

    #region Patch geometry

    /// <summary>Profile control points followed by start, middle and end of the arc.</summary>
    private static List<Point3d> GetProfileAndArcControls(Curve arc, Curve profile)
    {
        if (arc.PointAtStart.DistanceTo(profile.PointAtEnd) < PointTolerance)
        {
            profile.Reverse();
        }
        else if (arc.PointAtEnd.DistanceTo(profile.PointAtStart) < PointTolerance)
        {
            arc.Reverse();
        }
        else if (arc.PointAtEnd.DistanceTo(profile.PointAtEnd) < PointTolerance)
        {
            arc.Reverse();
            profile.Reverse();
        }

        List<Point3d> controls = profile.ToNurbsCurve().Points.Select(cp => cp.Location).ToList();
        controls.Add(arc.PointAtStart);
        controls.Add(arc.PointAtNormalizedLength(0.5));
        controls.Add(arc.PointAtEnd);
        return controls;
    }

    private Brep[] ReconstructPatches(List<Point3d> controls)
    {
        var breps = new Brep[controls.Count / ControlsPerPatch];
        for (int p = 0; p < breps.Length; p++)
            breps[p] = ReconstructPatch(controls.GetRange(p * ControlsPerPatch, ControlsPerPatch));
        return breps;
    }

    /// <summary>Sweeps the uniform cubic B-spline profile along the arc through the profile's start point.</summary>
    private Brep ReconstructPatch(IList<Point3d> controls)
    {
        const int degree = 3;
        NurbsCurve profile = NurbsCurve.Create(false, degree, controls.Take(profileControlCount));
        int knotCount = profileControlCount + degree - 1;
        for (int i = 0; i < knotCount; i++)
            profile.Knots[i] = i;

        Vector3d p1 = (Vector3d)controls[profileControlCount];
        Vector3d p2 = (Vector3d)controls[profileControlCount + 1];
        Vector3d p3 = (Vector3d)controls[profileControlCount + 2];
        Vector3d ab = p2 - p1;
        Vector3d ac = p3 - p1;
        Vector3d normal = Vector3d.CrossProduct(ab, ac);
        Vector3d center = p1 + (Vector3d.CrossProduct(normal, ab) * ac.SquareLength + Vector3d.CrossProduct(ac, normal) * ab.SquareLength)
            / normal.SquareLength * 0.5;

        Vector3d toStart = center - p1;
        Vector3d toEnd = center - p3;
        double cosAngle = toStart * toEnd / (toStart.Length * toEnd.Length);
        double arcAngle = Math.Acos(Math.Max(-1, Math.Min(1, cosAngle)));

        Vector3d axis = normal / normal.Length;
        Vector3d arcStart = (Vector3d)profile.PointAtStart;
        Vector3d radial = arcStart - center;
        Vector3d arcEnd = center + Rotate(radial, axis, arcAngle);
        Vector3d arcMid = center + Rotate(radial, axis, arcAngle * 0.5);
        var arc = new Arc((Point3d)arcStart, (Point3d)arcMid, (Point3d)arcEnd);

        Brep[] swept = new SweepOneRail().PerformSweep(arc.ToNurbsCurve(), profile);
        if (swept == null || swept.Length == 0)
            throw new InvalidOperationException("Could not sweep this patch. Check the profile and its three arc control points.");
        return swept[0];
    }

    /// <summary>Rodrigues rotation of v about a unit axis.</summary>
    private static Vector3d Rotate(Vector3d v, Vector3d axis, double angle)
    {
        double cos = Math.Cos(angle);
        return v * cos + Vector3d.CrossProduct(axis, v) * Math.Sin(angle) + axis * (axis * v) * (1 - cos);
    }

    #endregion

    #region Optimization

    private ObjectiveTerms OptimizePatchNetwork(ref List<Point3d> controls)
    {
        closenessTerm = weightCloseness > 0 ? BuildClosenessTerm() : null;
        gapTerm = weightGap > 0 ? BuildGapTerm() : null;
        tangentTerm = weightTangent > 0 ? BuildTangentTerm() : null;
        normalTerm = weightNormal > 0 ? BuildNormalTerm() : null;
        fairnessTerm = weightFairness > 0 ? BuildProfileFairnessTerm() : null;
        coplanarityTerm = weightCoplanarity > 0 ? BuildCoplanarityTerm() : null;

        double[] x = new double[controls.Count * 3];
        for (int i = 0; i < controls.Count; i++)
        {
            x[3 * i] = controls[i].X;
            x[3 * i + 1] = controls[i].Y;
            x[3 * i + 2] = controls[i].Z;
        }

        alglib.minlbfgsstate state;
        alglib.minlbfgsreport report;
        alglib.minlbfgscreate(x.Length, 5, x, out state);
        alglib.minlbfgssetcond(state, 0, 1e-5, 0, MaxOptimizationIterations);
        alglib.minlbfgsoptimize(state, EvaluateNetworkObjective, null, null);
        alglib.minlbfgsresults(state, out x, out report);

        controls = new List<Point3d>();
        for (int i = 0; i < x.Length; i += 3)
            controls.Add(new Point3d(x[i], x[i + 1], x[i + 2]));

        // Evaluate once more so the reported terms belong to the returned solution.
        double total = 0;
        EvaluateNetworkObjective(x, ref total, new double[x.Length], null);
        return lastObjective;
    }

    private void EvaluateNetworkObjective(double[] x, ref double func, double[] grad, object obj)
    {
        Array.Clear(grad, 0, grad.Length);
        var terms = new ObjectiveTerms();

        if (closenessTerm != null)
        {
            for (int p = 0; p < patchCount; p++)
                terms.Closeness += AccumulateCloseness(x, p, grad);
        }
        if (gapTerm != null)
            terms.Gap = AccumulateGlobal(gapTerm, x, grad, weightGap);
        if (tangentTerm != null)
            terms.Tangent = AccumulateGlobal(tangentTerm, x, grad, weightTangent);
        if (fairnessTerm != null)
        {
            for (int p = 0; p < patchCount; p++)
                terms.Fairness += AccumulateLocal(fairnessTerm, x, p, null, grad, weightFairness);
        }
        if (coplanarityTerm != null)
        {
            for (int p = 0; p < patchCount; p++)
                terms.Coplanarity += AccumulateLocal(coplanarityTerm, x, p, null, grad, weightCoplanarity);
        }
        if (normalTerm != null)
            terms.Normal = AccumulateGlobal(normalTerm, x, grad, weightNormal);

        terms.Total = terms.Closeness * weightCloseness + terms.Gap * weightGap
            + terms.Tangent * weightTangent + terms.Fairness * weightFairness
            + terms.Coplanarity * weightCoplanarity + terms.Normal * weightNormal;
        func = terms.Total;
        lastObjective = terms;
    }

    /// <summary>
    /// Closeness of one patch to its targets, including the optional boundary and symmetry
    /// attraction. Targets are fixed for this evaluation.
    /// </summary>
    private double AccumulateCloseness(double[] x, int patch, double[] grad)
    {
        int d = sampleDensity;
        var controls = new Point3d[ControlsPerPatch];
        for (int i = 0; i < ControlsPerPatch; i++)
        {
            int k = patch * VariablesPerPatch + 3 * i;
            controls[i] = new Point3d(x[k], x[k + 1], x[k + 2]);
        }
        Surface surface = ReconstructPatch(controls).Faces[0].ToNurbsSurface();
        Interval uDomain = surface.Domain(0);
        Interval vDomain = surface.Domain(1);

        int sampleCount = (d + 1) * (d + 1);
        var meshTargets = new double[sampleCount * 3];
        double[] boundaryTargets = weightBoundary > 0 ? new double[sampleCount * 3] : null;
        double[] symmetryTargets = weightSymmetry > 0 ? new double[sampleCount * 3] : null;

        int s = 0;
        for (int i = 0; i <= d; i++)
        {
            for (int j = 0; j <= d; j++, s++)
            {
                Point3d sample = surface.PointAt(uDomain.T0 + i * (uDomain.Length / d), vDomain.T0 + j * (vDomain.Length / d));
                Point3d target = useOriginalLayout ? OriginalLayoutTarget(patch, i, j, sample) : MeshTarget(patch, i, j, sample);
                bool onPatchBoundary = i == 0 || i == d || j == 0 || j == d;

                SetPoint(meshTargets, s, target);
                if (boundaryTargets != null)
                    SetPoint(boundaryTargets, s, onPatchBoundary && IsOnMeshBoundary(target) ? target : sample);
                if (symmetryTargets != null)
                    SetPoint(symmetryTargets, s, onPatchBoundary && IsOnSymmetryPlane(target) ? symPlane.ClosestPoint(sample) : sample);
            }
        }

        double error = AccumulateLocal(closenessTerm, x, patch, meshTargets, grad, weightCloseness);
        if (boundaryTargets != null)
            error += weightBoundary * AccumulateLocal(closenessTerm, x, patch, boundaryTargets, grad, weightBoundary * weightCloseness);
        if (symmetryTargets != null)
            error += weightSymmetry * AccumulateLocal(closenessTerm, x, patch, symmetryTargets, grad, weightSymmetry * weightCloseness);
        return error;
    }

    /// <summary>Target for a sample when fitting to the original patch layout (corners, sides and interior).</summary>
    private Point3d OriginalLayoutTarget(int patch, int i, int j, Point3d sample)
    {
        int d = sampleDensity;
        if (i == 0)
        {
            if (j == 0) return patchCorners[patch, 0];
            if (j == d) return patchCorners[patch, 3];
            return ClosestPointOnCurve(patchBoundaries[patch, 3], sample);
        }
        if (i == d)
        {
            if (j == 0) return patchCorners[patch, 1];
            if (j == d) return patchCorners[patch, 2];
            return ClosestPointOnCurve(patchBoundaries[patch, 1], sample);
        }
        if (j == 0) return ClosestPointOnCurve(patchBoundaries[patch, 0], sample);
        if (j == d) return ClosestPointOnCurve(patchBoundaries[patch, 2], sample);
        return targetMesh.ClosestPoint(sample);
    }

    /// <summary>Target for a sample when fitting to the target mesh. Samples on open patch edges go to the mesh boundary.</summary>
    private Point3d MeshTarget(int patch, int i, int j, Point3d sample)
    {
        int d = sampleDensity;
        List<int>[] neighbours = adjacency[patch].Neighbour;
        bool onOpenEdge = (i == 0 && neighbours[3][0] == -1) || (i == d && neighbours[1][0] == -1)
            || (j == 0 && neighbours[0][0] == -1) || (j == d && neighbours[2][0] == -1);

        Point3d boundaryPoint;
        if (onOpenEdge && TryClosestPointOnMeshBoundary(sample, out boundaryPoint))
            return boundaryPoint;
        return targetMesh.ClosestPoint(sample);
    }

    private bool TryClosestPointOnMeshBoundary(Point3d point, out Point3d closest)
    {
        closest = Point3d.Unset;
        double minDistance = double.MaxValue;
        foreach (Curve boundary in meshBoundaries)
        {
            Point3d candidate = ClosestPointOnCurve(boundary, point);
            double distance = point.DistanceTo(candidate);
            if (distance < minDistance)
            {
                minDistance = distance;
                closest = candidate;
            }
        }
        return meshBoundaries.Length > 0;
    }

    private bool IsOnMeshBoundary(Point3d point)
    {
        return meshBoundaries.Any(boundary => ClosestPointOnCurve(boundary, point).DistanceTo(point) < PointTolerance);
    }

    private bool IsOnSymmetryPlane(Point3d point)
    {
        return symPlane.ClosestPoint(point).DistanceTo(point) < PointTolerance;
    }

    private static Point3d ClosestPointOnCurve(Curve curve, Point3d point)
    {
        double t;
        curve.ClosestPoint(point, out t);
        return curve.PointAt(t);
    }

    private static void SetPoint(double[] values, int index, Point3d point)
    {
        values[3 * index] = point.X;
        values[3 * index + 1] = point.Y;
        values[3 * index + 2] = point.Z;
    }

    /// <summary>Evaluates a per-patch term (patch variables followed by optional extra inputs) and adds its gradient.</summary>
    private double AccumulateLocal(ICompiledTerm term, double[] x, int patch, double[] extraInputs, double[] grad, double gradientScale)
    {
        int offset = patch * VariablesPerPatch;
        int extraCount = extraInputs == null ? 0 : extraInputs.Length;
        var input = new double[VariablesPerPatch + extraCount];
        Array.Copy(x, offset, input, 0, VariablesPerPatch);
        if (extraCount > 0)
            Array.Copy(extraInputs, 0, input, VariablesPerPatch, extraCount);

        Tuple<double[], double> result = term.Differentiate(input);
        for (int k = 0; k < VariablesPerPatch; k++)
            grad[offset + k] += result.Item1[k] * gradientScale;
        return result.Item2;
    }

    private static double AccumulateGlobal(ICompiledTerm term, double[] x, double[] grad, double gradientScale)
    {
        Tuple<double[], double> result = term.Differentiate(x);
        for (int k = 0; k < x.Length; k++)
            grad[k] += result.Item1[k] * gradientScale;
        return result.Item2;
    }

    #endregion

    #region Symbolic patch geometry (AutoDiff)

    /// <summary>Rotational patch expressed in AutoDiff terms of its control-point coordinates.</summary>
    private sealed class SymbolicPatch
    {
        public Variable[] Profile;
        public TVec Center;
        public TVec Axis;
        public Term ArcAngle;
    }

    private struct SurfaceFrame
    {
        public TVec Point;
        public TVec ArcTangent;      // unit tangent along the arc (u direction)
        public TVec ProfileTangent;  // unit tangent along the profile (v direction)
    }

    private static Variable[] CreateVariables(int count)
    {
        var variables = new Variable[count];
        for (int i = 0; i < count; i++)
            variables[i] = new Variable();
        return variables;
    }

    private static TVec PointAt(Variable[] variables, int index)
    {
        return new TVec(variables[index], variables[index + 1], variables[index + 2]);
    }

    private static TVec Normalize(TVec v)
    {
        return v * TermBuilder.Power(v.NormSquared, -0.5);
    }

    private static TVec Rotate(TVec v, TVec axis, Term angle)
    {
        Term cos = Cos(angle);
        return v * cos + TVec.CrossProduct(axis, v) * Sin(angle) + axis * (axis * v) * (1 - cos);
    }

    /// <summary>Builds the symbolic patch whose variables start at <paramref name="offset"/>.</summary>
    private SymbolicPatch CreateSymbolicPatch(Variable[] variables, int offset)
    {
        var profile = new Variable[profileControlCount * 3];
        Array.Copy(variables, offset, profile, 0, profile.Length);

        int arcOffset = offset + profileControlCount * 3;
        TVec p1 = PointAt(variables, arcOffset);
        TVec p2 = PointAt(variables, arcOffset + 3);
        TVec p3 = PointAt(variables, arcOffset + 6);
        TVec ab = p2 - p1;
        TVec ac = p3 - p1;
        TVec normal = TVec.CrossProduct(ab, ac);
        TVec center = p1 + (TVec.CrossProduct(normal, ab) * ac.NormSquared + TVec.CrossProduct(ac, normal) * ab.NormSquared)
            * TermBuilder.Power(normal.NormSquared, -1) * 0.5;
        Term arcAngle = Acos(TVec.InnerProduct(center - p1, center - p3)
            * TermBuilder.Power((center - p1).NormSquared, -0.5) * TermBuilder.Power((center - p3).NormSquared, -0.5));

        return new SymbolicPatch { Profile = profile, Center = center, Axis = Normalize(normal), ArcAngle = arcAngle };
    }

    /// <summary>Surface point at arc fraction u in [0, 1] and profile parameter v in [0, profileControlCount - 3].</summary>
    private TVec SurfacePoint(SymbolicPatch patch, double u, double v)
    {
        TVec radial = EvaluateCubicProfile(patch.Profile, v) - patch.Center;
        return patch.Center + Rotate(radial, patch.Axis, patch.ArcAngle * u);
    }

    /// <summary>Surface point and unit tangents at normalized (u, v) in [0, 1] x [0, 1].</summary>
    private SurfaceFrame EvaluateFrame(SymbolicPatch patch, double u, double v)
    {
        Term angle = patch.ArcAngle * u;
        TVec radial = EvaluateCubicProfile(patch.Profile, v * (profileControlCount - 3)) - patch.Center;
        TVec point = patch.Center + Rotate(radial, patch.Axis, angle);
        TVec profileTangent = Rotate(Normalize(EvaluateCubicTangent(patch.Profile, v)), patch.Axis, angle);
        TVec arcTangent = Normalize(TVec.CrossProduct(point - patch.Center, patch.Axis));
        return new SurfaceFrame { Point = point, ArcTangent = arcTangent, ProfileTangent = profileTangent };
    }

    private TVec EvaluateCubicProfile(Variable[] controls, double v) { return EvaluateUniformCubic(controls, v, 0); }
    private TVec EvaluateCubicTangent(Variable[] controls, double v) { return EvaluateUniformCubic(controls, v, 1); }
    private TVec EvaluateCubicSecondDerivative(Variable[] controls, double v) { return EvaluateUniformCubic(controls, v, 2); }

    /// <summary>Uniform cubic B-spline (or its derivative) at v in [0, profileControlCount - 3].</summary>
    private TVec EvaluateUniformCubic(Variable[] controls, double v, int derivative)
    {
        if (v >= profileControlCount - 3)
            v = profileControlCount - 3 - 1e-5;
        if (v < 0)
            v = 0;

        int segment = (int)Math.Floor(v);
        double t = v - segment;
        double w0, w1, w2, w3;
        switch (derivative)
        {
            case 0:
                w0 = ((-t + 3) * t - 3) * t + 1;
                w1 = ((3 * t - 6) * t + 0) * t + 4;
                w2 = ((-3 * t + 3) * t + 3) * t + 1;
                w3 = t * t * t;
                break;
            case 1:
                w0 = -3 * t * t + 6 * t - 3;
                w1 = 9 * t * t - 12 * t;
                w2 = -9 * t * t + 6 * t + 3;
                w3 = 3 * t * t;
                break;
            default:
                w0 = -6 * t + 6;
                w1 = 18 * t - 12;
                w2 = -18 * t + 6;
                w3 = 6 * t;
                break;
        }

        int k = segment * 3;
        return PointAt(controls, k) * (w0 / 6.0) + PointAt(controls, k + 3) * (w1 / 6.0)
            + PointAt(controls, k + 6) * (w2 / 6.0) + PointAt(controls, k + 9) * (w3 / 6.0);
    }

    /// <summary>Shared edges that carry gap and smoothness terms: one entry per matched pair.</summary>
    private IEnumerable<int[]> SharedEdges()
    {
        for (int p = 0; p < patchCount; p++)
            for (int e = 0; e < 4; e++)
                if (adjacency[p].Neighbour[e][0] != -1 && !adjacency[p].IsAttached[e])
                    yield return new[] { p, e, adjacency[p].Neighbour[e][0], adjacency[p].NeighbourEdge[e][0] };
    }

    private SymbolicPatch[] CreateSymbolicNetwork(out Variable[] variables)
    {
        variables = CreateVariables(VariablesPerPatch * patchCount);
        var patches = new SymbolicPatch[patchCount];
        for (int p = 0; p < patchCount; p++)
            patches[p] = CreateSymbolicPatch(variables, p * VariablesPerPatch);
        return patches;
    }

    #endregion

    #region Objective terms

    /// <summary>
    /// Squared distances between a grid of patch samples and target points.
    /// Inputs: patch control coordinates, then (sampleDensity + 1)^2 target points.
    /// </summary>
    private ICompiledTerm BuildClosenessTerm()
    {
        int sampleCount = (sampleDensity + 1) * (sampleDensity + 1);
        Variable[] variables = CreateVariables(VariablesPerPatch + sampleCount * 3);
        SymbolicPatch patch = CreateSymbolicPatch(variables, 0);

        Term error = 0;
        int s = 0;
        for (int i = 0; i <= sampleDensity; i++)
        {
            for (int j = 0; j <= sampleDensity; j++, s++)
            {
                double u = i / (double)sampleDensity;
                double v = j * (profileControlCount - 3) / (double)sampleDensity;
                TVec target = PointAt(variables, VariablesPerPatch + 3 * s);
                error += (SurfacePoint(patch, u, v) - target).NormSquared;
            }
        }
        return error.Compile(variables);
    }

    /// <summary>Squared distances between paired samples on shared edges.</summary>
    private ICompiledTerm BuildGapTerm()
    {
        Variable[] variables;
        SymbolicPatch[] patches = CreateSymbolicNetwork(out variables);
        double profileSpan = profileControlCount - 3;

        Term error = 0;
        foreach (int[] shared in SharedEdges())
        {
            int p = shared[0], e = shared[1], neighbour = shared[2];
            Tuple<double, double>[] uv = adjacency[p].EdgeUV[e];
            Tuple<double, double>[] neighbourUV = adjacency[p].NeighbourUV[e];
            for (int k = 0; k < uv.Length; k++)
            {
                TVec a = SurfacePoint(patches[p], uv[k].Item1, uv[k].Item2 * profileSpan);
                TVec b = SurfacePoint(patches[neighbour], neighbourUV[k].Item1, neighbourUV[k].Item2 * profileSpan);
                error += (a - b).NormSquared;
            }
        }
        return error.Compile(variables);
    }

    /// <summary>
    /// G1 continuity at the ends of shared edges meeting at boundary or T-junction corners
    /// (valence 2): the cross-edge tangents of both patches and the line between their end points
    /// are made collinear.
    /// </summary>
    private ICompiledTerm BuildTangentTerm()
    {
        Variable[] variables;
        SymbolicPatch[] patches = CreateSymbolicNetwork(out variables);

        Term error = 0;
        foreach (int[] shared in SharedEdges())
        {
            int p = shared[0], e = shared[1], neighbour = shared[2], neighbourEdge = EdgeIndex(shared[3]);
            Tuple<double, double>[] uv = adjacency[p].EdgeUV[e];
            Tuple<double, double>[] neighbourUV = adjacency[p].NeighbourUV[e];

            foreach (int k in new[] { 0, uv.Length - 1 })
            {
                double valence = k == 0 ? adjacency[p].Valence[e] : adjacency[p].Valence[(e + 1) % 4];
                if (valence != 2)
                    continue;

                SurfaceFrame a = EvaluateFrame(patches[p], uv[k].Item1, uv[k].Item2);
                SurfaceFrame b = EvaluateFrame(patches[neighbour], neighbourUV[k].Item1, neighbourUV[k].Item2);

                // Edges 0 and 2 run along the arc, so their cross-edge direction is the profile tangent.
                TVec crossA = e % 2 == 0 ? a.ProfileTangent : a.ArcTangent;
                TVec crossB = neighbourEdge % 2 == 0 ? b.ProfileTangent : b.ArcTangent;
                TVec connection = Normalize(a.Point - b.Point);

                error += TermBuilder.Power(1 - TermBuilder.Power(TVec.InnerProduct(crossA, crossB), 2), 2);
                error += TermBuilder.Power(1 - TermBuilder.Power(TVec.InnerProduct(crossA, connection), 2), 2);
                error += TermBuilder.Power(1 - TermBuilder.Power(TVec.InnerProduct(crossB, connection), 2), 2);
            }
        }
        return error.Compile(variables);
    }

    /// <summary>
    /// Matching surface normals along shared edges, plus a relaxed gap term that keeps the line
    /// between paired samples orthogonal to both normals.
    /// </summary>
    private ICompiledTerm BuildNormalTerm()
    {
        Variable[] variables;
        SymbolicPatch[] patches = CreateSymbolicNetwork(out variables);

        Term error = 0;
        foreach (int[] shared in SharedEdges())
        {
            int p = shared[0], e = shared[1], neighbour = shared[2];
            Tuple<double, double>[] uv = adjacency[p].EdgeUV[e];
            Tuple<double, double>[] neighbourUV = adjacency[p].NeighbourUV[e];

            for (int k = 0; k < uv.Length; k++)
            {
                SurfaceFrame a = EvaluateFrame(patches[p], uv[k].Item1, uv[k].Item2);
                SurfaceFrame b = EvaluateFrame(patches[neighbour], neighbourUV[k].Item1, neighbourUV[k].Item2);
                TVec normalA = Normalize(TVec.CrossProduct(a.ArcTangent, a.ProfileTangent));
                TVec normalB = Normalize(TVec.CrossProduct(b.ArcTangent, b.ProfileTangent));
                TVec connection = Normalize(a.Point - b.Point);

                error += TermBuilder.Power(1 - TermBuilder.Power(TVec.InnerProduct(normalA, normalB), 2), 2);
                error += TermBuilder.Power(TVec.InnerProduct(normalA, connection), 4);
                error += TermBuilder.Power(TVec.InnerProduct(connection, normalB), 4);
            }
        }
        return error.Compile(variables);
    }

    /// <summary>Integrated squared first and second derivatives of the profile (trapezoidal rule).</summary>
    private ICompiledTerm BuildProfileFairnessTerm()
    {
        Variable[] variables = CreateVariables(VariablesPerPatch);
        const int steps = 100;
        double span = profileControlCount - 3;
        double dt = span / steps;

        Term error = 0.0;
        for (int i = 0; i < steps; ++i)
        {
            double t = i * dt;
            error += (EvaluateCubicTangent(variables, t).NormSquared + EvaluateCubicTangent(variables, t + dt).NormSquared) * 0.5 * dt;
        }
        for (int i = 0; i < steps; ++i)
        {
            double t = i * dt;
            error += (EvaluateCubicSecondDerivative(variables, t).NormSquared + EvaluateCubicSecondDerivative(variables, t + dt).NormSquared) * 0.5 * dt;
        }
        return error.Compile(variables);
    }

    /// <summary>Keeps the profile in a plane through the rotation axis (squared tetrahedron volumes).</summary>
    private ICompiledTerm BuildCoplanarityTerm()
    {
        Variable[] variables = CreateVariables(VariablesPerPatch);
        SymbolicPatch patch = CreateSymbolicPatch(variables, 0);
        TVec axisStart = patch.Center + patch.Axis;
        TVec axisEnd = patch.Center - patch.Axis;
        TVec axisDirection = axisEnd - axisStart;

        Term error = 0.0;
        for (int i = 0; i < profileControlCount; i++)
        {
            TVec a = PointAt(variables, 3 * i) - axisStart;
            TVec b = PointAt(variables, 3 * i + 3) - axisStart;
            error += TermBuilder.Power(TVec.CrossProduct(axisDirection, a) * b, 2);
        }
        return error.Compile(variables);
    }

    #endregion

    #region Tessellation

    /// <summary>
    /// Assigns one subdivision count to every strip of opposite patch edges, from the mean edge
    /// length and the target panel length. Strips that end on a long T-junction edge are covered
    /// by the strips of the short edges.
    /// </summary>
    private void UpdateStripSubdivisions(Brep[] breps, double panelLength)
    {
        for (int startPatch = 0; startPatch < breps.Length; startPatch++)
        {
            for (int startEdge = 0; startEdge < 2; startEdge++)
            {
                if (adjacency[startPatch].Subdivisions[startEdge] > 0)
                    continue;

                var strip = new List<int[]>();
                double totalLength = 0.0;
                bool isLoop = false;
                bool touchesLongEdge = false;
                bool inTJunction = false;
                double tLeft = 0.0;
                double[] segment = new double[2];

                // First direction: across the opposite edge of each patch.
                int p = startPatch, e = startEdge;
                for (int step = 0; step < MaxStripLength; step++)
                {
                    if (step == 0 && IsLongEdge(p, e))
                    {
                        touchesLongEdge = true;
                        break;
                    }
                    totalLength += AddStripEdge(strip, breps, p, e, inTJunction ? segment : null);

                    int opposite = (e + 2) % 4;
                    if (!inTJunction && IsLongEdge(p, opposite))
                    {
                        touchesLongEdge = true;
                        break;
                    }
                    totalLength += AddStripEdge(strip, breps, p, opposite, inTJunction ? ReverseSegment(segment) : null);

                    if (adjacency[p].Neighbour[opposite][0] == -1)
                        break;

                    int nextPatch, nextEdge;
                    if (inTJunction && IsLongEdge(p, opposite))
                    {
                        PickTJunctionNeighbour(breps, p, opposite, tLeft, out nextPatch, out nextEdge);
                        inTJunction = false;
                    }
                    else
                    {
                        nextPatch = adjacency[p].Neighbour[opposite][0];
                        nextEdge = EdgeIndex(adjacency[p].NeighbourEdge[opposite][0]);
                        if (inTJunction && !IsReversed(adjacency[p].NeighbourEdge[opposite][0]))
                            segment = ReverseSegment(segment);
                    }

                    if (IsLongEdge(nextPatch, nextEdge))
                    {
                        inTJunction = true;
                        segment = TJunctionSegment(breps, nextPatch, nextEdge, p, opposite, out tLeft);
                    }

                    if (nextPatch == startPatch && nextEdge == startEdge)
                    {
                        isLoop = true;
                        break;
                    }
                    p = nextPatch;
                    e = nextEdge;
                }

                // Second direction: across the neighbour of the starting edge.
                inTJunction = false;
                p = startPatch;
                e = startEdge;
                for (int step = 0; step < MaxStripLength && !isLoop && !touchesLongEdge; step++)
                {
                    int nextPatch = adjacency[p].Neighbour[e][0];
                    if (nextPatch == -1)
                        break;
                    int nextEdge = EdgeIndex(adjacency[p].NeighbourEdge[e][0]);

                    if (IsLongEdge(nextPatch, nextEdge))
                    {
                        inTJunction = true;
                        segment = TJunctionSegment(breps, nextPatch, nextEdge, p, e, out tLeft);
                    }
                    totalLength += AddStripEdge(strip, breps, nextPatch, nextEdge, inTJunction ? segment : null);

                    int opposite = (nextEdge + 2) % 4;
                    if (IsLongEdge(nextPatch, opposite))
                    {
                        touchesLongEdge = true;
                        break;
                    }

                    if (!inTJunction)
                    {
                        totalLength += AddStripEdge(strip, breps, nextPatch, opposite, null);
                    }
                    else
                    {
                        totalLength += AddStripEdge(strip, breps, nextPatch, opposite, ReverseSegment(segment));
                        if (!IsReversed(adjacency[nextPatch].NeighbourEdge[opposite][0]))
                            segment = ReverseSegment(segment);
                    }

                    if (adjacency[nextPatch].Neighbour[opposite][0] == -1)
                        break;
                    p = nextPatch;
                    e = opposite;
                }

                if (touchesLongEdge)
                    continue;

                double subdivisions = Math.Round(totalLength / strip.Count / panelLength);
                if (!Rhino.RhinoMath.IsValidDouble(subdivisions) || subdivisions < 1 || subdivisions > int.MaxValue)
                    throw new ArgumentException("The target panel length gives an invalid subdivision count for a patch strip. Adjust the length.");
                foreach (int[] item in strip)
                    adjacency[item[0]].Subdivisions[item[1]] += subdivisions;
            }
        }
    }

    private static double[] ReverseSegment(double[] segment)
    {
        return new[] { 1 - segment[1], 1 - segment[0] };
    }

    /// <summary>Adds an edge to a strip and returns its length, or the length of a normalized sub-segment of it.</summary>
    private static double AddStripEdge(List<int[]> strip, Brep[] breps, int patch, int edge, double[] segment)
    {
        strip.Add(new[] { patch, edge });
        if (segment == null)
            return breps[patch].Edges[edge].GetLength();
        return NormalizedEdge(breps, patch, edge).GetLength(new Interval(segment[0], segment[1]));
    }

    /// <summary>The half of a long edge that is covered by the short edge meeting it.</summary>
    private static double[] TJunctionSegment(Brep[] breps, int longPatch, int longEdge, int shortPatch, int shortEdge, out double tMid)
    {
        Curve curve = NormalizedEdge(breps, longPatch, longEdge);
        curve.ClosestPoint(breps[shortPatch].Edges[shortEdge].PointAtNormalizedLength(0.5), out tMid);
        return tMid > 0.5 ? new[] { 1 - (1 - tMid) * 2, 1 } : new[] { 0, 2 * tMid };
    }

    /// <summary>Chooses which of the two short edges on a long edge continues the current strip.</summary>
    private void PickTJunctionNeighbour(Brep[] breps, int patch, int edge, double tLeft, out int neighbour, out int neighbourEdge)
    {
        Curve curve = NormalizedEdge(breps, patch, edge);
        var candidates = new int[2, 2];
        var offsets = new double[2];
        for (int slot = 0; slot < 2; slot++)
        {
            candidates[slot, 0] = adjacency[patch].Neighbour[edge][slot];
            candidates[slot, 1] = EdgeIndex(adjacency[patch].NeighbourEdge[edge][slot]);
            double t;
            curve.ClosestPoint(breps[candidates[slot, 0]].Edges[candidates[slot, 1]].PointAtNormalizedLength(0.5), out t);
            offsets[slot] = Math.Abs(tLeft + t - 1);
        }
        int best = offsets[0] <= offsets[1] ? 0 : 1;
        neighbour = candidates[best, 0];
        neighbourEdge = candidates[best, 1];
    }

    private static Curve NormalizedEdge(Brep[] breps, int patch, int edge)
    {
        Curve curve = breps[patch].Edges[edge].DuplicateCurve();
        curve.Domain = new Interval(0, 1);
        return curve;
    }

    private List<Surface> TessellatePatches(Brep[] breps, out List<int> colors)
    {
        var panels = new List<Surface>();
        colors = new List<int>();
        int rowColor = 0;
        for (int p = 0; p < breps.Length; p++)
        {
            int uCount = (int)adjacency[p].Subdivisions[0];
            int vCount = (int)adjacency[p].Subdivisions[1];
            panels.AddRange(DivideSurface(breps[p].Faces[0], uCount, vCount));
            for (int row = 0; row < vCount; row++, rowColor++)
                colors.AddRange(Enumerable.Repeat(rowColor, uCount));
        }
        return panels;
    }

    private static List<Surface> DivideSurface(Surface surface, int uCount, int vCount)
    {
        var panels = new List<Surface>();
        Interval uDomain = surface.Domain(0);
        Interval vDomain = surface.Domain(1);
        double uStep = (uDomain.Max - uDomain.Min) / uCount;
        double vStep = (vDomain.Max - vDomain.Min) / vCount;
        for (int j = 0; j < vCount; j++)
        {
            for (int i = 0; i < uCount; i++)
            {
                panels.Add(surface.Trim(
                    new Interval(uDomain.Min + i * uStep, uDomain.Min + (i + 1) * uStep),
                    new Interval(vDomain.Min + j * vStep, vDomain.Min + (j + 1) * vStep)));
            }
        }
        return panels;
    }

    #endregion

    #region Panel mesh

    /// <summary>
    /// Builds one quad per panel and averages the vertices of neighbouring patches along shared
    /// edges and around corners. Returns the stitched mesh. <paramref name="smoothedMesh"/> is the
    /// stitched mesh after smoothing the transition region. <paramref name="faceColors"/> holds the
    /// panel row per face, or -1 for faces that were stitched or smoothed.
    /// </summary>
    private Mesh BuildPanelMesh(Brep[] breps, out Mesh smoothedMesh, out List<int> faceColors)
    {
        faceColors = new List<int>();
        var stitchedVertices = new List<Point3d>();
        var mesh = new Mesh();
        int rowColor = 0;

        for (int p = 0; p < breps.Length; p++)
        {
            Surface surface = breps[p].Faces[0];
            int m = (int)adjacency[p].Subdivisions[0];
            int n = (int)adjacency[p].Subdivisions[1];
            Interval uDomain = surface.Domain(0);
            Interval vDomain = surface.Domain(1);
            double uStep = (uDomain.Max - uDomain.Min) / m;
            double vStep = (vDomain.Max - vDomain.Min) / n;

            for (int jj = 0; jj < n; jj++, rowColor++)
            {
                for (int ii = 0; ii < m; ii++)
                {
                    double u0 = uDomain.Min + ii * uStep, u1 = uDomain.Min + (ii + 1) * uStep;
                    double v0 = vDomain.Min + jj * vStep, v1 = vDomain.Min + (jj + 1) * vStep;

                    var quad = new Mesh();
                    quad.Vertices.Add(surface.PointAt(u0, v0));
                    quad.Vertices.Add(surface.PointAt(u1, v0));
                    quad.Vertices.Add(surface.PointAt(u1, v1));
                    quad.Vertices.Add(surface.PointAt(u0, v1));
                    quad.Faces.AddFace(0, 1, 2, 3);

                    bool stitched = false;
                    int corner = PanelCorner(ii, jj, m, n);
                    if (corner >= 0)
                    {
                        stitched = StitchCornerPanel(quad, breps, p, corner, stitchedVertices);
                    }
                    else
                    {
                        int edge = PanelBoundaryEdge(ii, jj, m, n);
                        if (edge >= 0)
                            stitched = StitchBoundaryPanel(quad, breps, p, edge, edge % 2 == 0 ? ii : jj, stitchedVertices);
                    }

                    mesh.Append(quad);
                    faceColors.Add(stitched ? -1 : rowColor);
                }
            }
        }

        AverageCoincidentVertices(mesh, VertexMergeTolerance);
        mesh.FaceNormals.ComputeFaceNormals();
        mesh.Normals.ComputeNormals();
        mesh.UnifyNormals();
        mesh.Normals.ComputeNormals();
        mesh.Vertices.CombineIdentical(true, true);
        mesh.Weld(0.001);
        mesh.Vertices.CullUnused();

        Mesh stitchedMesh = mesh.DuplicateMesh();
        List<Point3d> freePoints = stitchedVertices.Distinct(new Point3dComparer(VertexMergeTolerance)).ToList();
        smoothedMesh = SmoothTransitionRegion(mesh, freePoints, faceColors);
        return stitchedMesh;
    }

    private static int PanelCorner(int ii, int jj, int m, int n)
    {
        if (ii == 0 && jj == 0) return 0;
        if (ii == m - 1 && jj == 0) return 1;
        if (ii == m - 1 && jj == n - 1) return 2;
        if (ii == 0 && jj == n - 1) return 3;
        return -1;
    }

    private static int PanelBoundaryEdge(int ii, int jj, int m, int n)
    {
        if (ii > 0 && jj == 0) return 0;
        if (ii == m - 1 && jj > 0) return 1;
        if (ii > 0 && jj == n - 1) return 2;
        if (ii == 0 && jj > 0) return 3;
        return -1;
    }

    /// <summary>Point on a neighbour's edge at parameter t measured in that edge's matched direction.</summary>
    private static Point3d PointOnNeighbourEdge(Brep[] breps, int neighbour, int edgeCode, double t)
    {
        return NormalizedEdge(breps, neighbour, EdgeIndex(edgeCode)).PointAt(IsReversed(edgeCode) ? 1 - t : t);
    }

    /// <summary>
    /// Stitches a corner panel: averages the patch corner over all patches around it (or handles a
    /// T-junction) and moves the two adjacent boundary vertices halfway to the neighbour panels.
    /// </summary>
    private bool StitchCornerPanel(Mesh quad, Brep[] breps, int patch, int corner, List<Point3d> stitchedVertices)
    {
        PatchAdjacency adj = adjacency[patch];
        Point3d sum = quad.Vertices[corner];
        int count = 1;
        bool isClosedFan = false;
        bool isTJunction = false;

        // Walk around the corner, starting across this corner's outgoing edge.
        int face = patch, edge = corner;
        bool outgoing = true;
        for (int k = 0; k < 10; k++)
        {
            int slot = (!outgoing && adjacency[face].Neighbour[edge].Count > 1) ? 1 : 0;
            int neighbour = adjacency[face].Neighbour[edge][slot];
            int neighbourEdge = adjacency[face].NeighbourEdge[edge][slot];
            if (neighbour < 0)
                break;
            if (neighbour == patch)
            {
                isClosedFan = true;
                break;
            }
            face = neighbour;

            if (IsLongEdge(neighbour, EdgeIndex(neighbourEdge)))
            {
                isTJunction = IsCornerTJunction(patch, corner, neighbour, neighbourEdge, count);
                if (isTJunction)
                {
                    sum += TJunctionCornerContribution(breps, patch, corner, neighbour, neighbourEdge, count);
                    count = 4;
                    break;
                }
            }
            StepAroundCorner(breps, neighbour, neighbourEdge, true, ref sum, ref edge, ref outgoing);
            count++;
        }

        // Walk the other way when the fan around the corner is open.
        if (!isClosedFan && !isTJunction)
        {
            face = patch;
            edge = corner;
            outgoing = true;
            for (int k = 0; k < 10; k++)
            {
                int neighbour, neighbourEdge;
                if (outgoing)
                {
                    int previous = (edge + 3) % 4;
                    int slot = adjacency[face].Neighbour[previous].Count > 1 ? 1 : 0;
                    neighbour = adjacency[face].Neighbour[previous][slot];
                    neighbourEdge = adjacency[face].NeighbourEdge[previous][slot];
                }
                else
                {
                    neighbour = adjacency[face].Neighbour[(edge + 1) % 4][0];
                    neighbourEdge = adjacency[face].NeighbourEdge[(edge + 1) % 4][0];
                }
                if (neighbour < 0)
                    break;
                face = neighbour;
                StepAroundCorner(breps, neighbour, neighbourEdge, false, ref sum, ref edge, ref outgoing);
                count++;
            }
        }

        bool stitched = count > 1;
        quad.Vertices[corner] = (Point3f)(sum / count);
        if (stitched)
            stitchedVertices.Add(quad.Vertices[corner]);

        int previousEdge = (corner + 3) % 4;
        int previousSlot = adj.Neighbour[previousEdge].Count > 1 ? 1 : 0;
        stitched |= StitchCornerEdgeVertex(quad, breps, patch, previousEdge, previousSlot, previousEdge, true, isTJunction, stitchedVertices);
        stitched |= StitchCornerEdgeVertex(quad, breps, patch, corner, 0, (corner + 1) % 4, false, isTJunction, stitchedVertices);
        return stitched;
    }

    /// <summary>
    /// Adds the corner of the neighbouring patch and continues around the corner. Walking forward
    /// enters across outgoing edges; walking backward enters across incoming edges.
    /// </summary>
    private static void StepAroundCorner(Brep[] breps, int neighbour, int neighbourEdge, bool forward,
        ref Point3d sum, ref int edge, ref bool outgoing)
    {
        int e = EdgeIndex(neighbourEdge);
        bool continueOutgoing = IsReversed(neighbourEdge) == outgoing;
        if (forward)
        {
            sum += continueOutgoing ? breps[neighbour].Edges[e].PointAtEnd : breps[neighbour].Edges[e].PointAtStart;
            edge = continueOutgoing ? (e + 1) % 4 : (e + 3) % 4;
        }
        else
        {
            sum += continueOutgoing ? breps[neighbour].Edges[e].PointAtStart : breps[neighbour].Edges[e].PointAtEnd;
            edge = e;
        }
        outgoing = continueOutgoing;
    }

    private bool IsCornerTJunction(int patch, int corner, int neighbour, int neighbourEdge, int visited)
    {
        int first = adjacency[neighbour].Neighbour[EdgeIndex(neighbourEdge)][0];
        int second = adjacency[neighbour].Neighbour[EdgeIndex(neighbourEdge)][1];
        if (visited == 1)
        {
            int nextNeighbour = adjacency[patch].Neighbour[(corner + 1) % 4][0];
            return nextNeighbour != first && nextNeighbour != second;
        }
        if (visited == 2)
        {
            int previous = adjacency[patch].Neighbour[corner][0];
            return (patch == first && previous == second) || (patch == second && previous == first);
        }
        return false;
    }

    /// <summary>
    /// Points added to the corner sum at a T-junction, where the corner lies inside a long edge.
    /// The panel vertex on the long edge counts twice, so the corner is the mean of four points.
    /// </summary>
    private Point3d TJunctionCornerContribution(Brep[] breps, int patch, int corner, int neighbour, int neighbourEdge, int visited)
    {
        PatchAdjacency adj = adjacency[patch];
        if (visited == 1)
        {
            int longEdge = EdgeIndex(neighbourEdge);
            Curve curve = NormalizedEdge(breps, neighbour, longEdge);
            double ratio = adj.Subdivisions[corner] / adjacency[neighbour].Subdivisions[longEdge];
            int slot = IsReversed(neighbourEdge) ? 1 : 0;
            int next = adjacency[neighbour].Neighbour[longEdge][slot];
            int nextEdge = adjacency[neighbour].NeighbourEdge[longEdge][slot];
            BrepEdge nextCurve = breps[next].Edges[EdgeIndex(nextEdge)];

            if (!IsReversed(neighbourEdge))
                return curve.PointAt(1 - ratio) * 2 + (Vector3d)(IsReversed(nextEdge) ? nextCurve.PointAtStart : nextCurve.PointAtEnd);
            return curve.PointAt(ratio) * 2 + (Vector3d)(IsReversed(nextEdge) ? nextCurve.PointAtEnd : nextCurve.PointAtStart);
        }

        int second = adj.Neighbour[corner][0];
        int secondEdge = adj.NeighbourEdge[corner][0];
        int sideEdge = IsReversed(secondEdge) ? (EdgeIndex(secondEdge) + 1) % 4 : (secondEdge + 3) % 4;
        int third = adjacency[second].Neighbour[sideEdge][0];
        int thirdEdge = adjacency[second].NeighbourEdge[sideEdge][0];
        Curve thirdCurve = NormalizedEdge(breps, third, EdgeIndex(thirdEdge));
        double r = adjacency[second].Subdivisions[sideEdge] / adjacency[third].Subdivisions[EdgeIndex(thirdEdge)];
        bool fromStart = IsReversed(secondEdge) == IsReversed(thirdEdge);
        return thirdCurve.PointAt(fromStart ? r : 1 - r) * 2;
    }

    /// <summary>Moves a boundary vertex of a corner panel halfway to the matching vertex of the neighbour panel.</summary>
    private bool StitchCornerEdgeVertex(Mesh quad, Brep[] breps, int patch, int edge, int slot, int vertex,
        bool isPreviousEdge, bool isTJunction, List<Point3d> stitchedVertices)
    {
        int neighbour = adjacency[patch].Neighbour[edge][slot];
        int neighbourEdge = adjacency[patch].NeighbourEdge[edge][slot];
        if (neighbour < 0)
            return false;

        int e = EdgeIndex(neighbourEdge);
        Curve curve = NormalizedEdge(breps, neighbour, e);
        double s = adjacency[neighbour].Subdivisions[e];
        double towardEnd, towardStart;
        if (isTJunction && IsLongEdge(neighbour, e))
        {
            double own = adjacency[patch].Subdivisions[edge];
            towardEnd = (own - 1) / s;
            towardStart = (s - own + 1) / s;
        }
        else
        {
            towardEnd = 1 - 1 / s;
            towardStart = 1 / s;
        }
        Point3d neighbourPoint = curve.PointAt(isPreviousEdge != IsReversed(neighbourEdge) ? towardEnd : towardStart);

        quad.Vertices[vertex] = (Point3f)((quad.Vertices[vertex] + neighbourPoint) / 2.0);
        stitchedVertices.Add(quad.Vertices[vertex]);
        return true;
    }

    /// <summary>
    /// Moves the two vertices of a panel on a shared patch edge halfway to the matching panel
    /// vertices of the neighbour. On a long T-junction edge the junction vertex averages four points.
    /// </summary>
    private bool StitchBoundaryPanel(Mesh quad, Brep[] breps, int patch, int edge, int index, List<Point3d> stitchedVertices)
    {
        PatchAdjacency adj = adjacency[patch];
        int neighbour = adj.Neighbour[edge][0];
        int neighbourEdge = adj.NeighbourEdge[edge][0];
        if (neighbour < 0)
            return false;

        // Edges 0 and 1 run along increasing panel index, edges 2 and 3 against it.
        bool forward = edge < 2;
        bool isLong = adj.Neighbour[edge].Count > 1;
        int first = -1, firstEdge = -1, second = -1, secondEdge = -1;
        double firstCount = -1, secondCount = -1, junction = -1;
        double count = adjacency[neighbour].Subdivisions[EdgeIndex(neighbourEdge)];
        double num = index;

        if (isLong)
        {
            first = adj.Neighbour[edge][0];
            firstEdge = adj.NeighbourEdge[edge][0];
            second = adj.Neighbour[edge][1];
            secondEdge = adj.NeighbourEdge[edge][1];
            firstCount = adjacency[first].Subdivisions[EdgeIndex(firstEdge)];
            secondCount = adjacency[second].Subdivisions[EdgeIndex(secondEdge)];
            junction = forward ? firstCount : secondCount;  // panels before the junction, in index order

            bool beforeJunction = index < junction;
            bool useFirst = forward == beforeJunction;
            neighbour = useFirst ? first : second;
            neighbourEdge = useFirst ? firstEdge : secondEdge;
            count = useFirst ? firstCount : secondCount;
            num = beforeJunction ? index : index - junction;
        }

        if (IsLongEdge(neighbour, EdgeIndex(neighbourEdge)))
        {
            double t;
            patchBoundaries[neighbour, EdgeIndex(neighbourEdge)].ClosestPoint(patchCorners[patch, edge], out t);
            bool startsInside = 0.1 < t && t < 0.9;
            if (startsInside == forward)
                num += adjacency[neighbour].Subdivisions[EdgeIndex(neighbourEdge)] - adj.Subdivisions[edge];
        }

        Point3d pointA, pointB;
        if (forward)
        {
            pointA = PointOnNeighbourEdge(breps, neighbour, neighbourEdge, num / count);
            pointB = PointOnNeighbourEdge(breps, neighbour, neighbourEdge, (num + 1) / count);
        }
        else
        {
            pointA = PointOnNeighbourEdge(breps, neighbour, neighbourEdge, 1 - (num + 1) / count);
            pointB = PointOnNeighbourEdge(breps, neighbour, neighbourEdge, 1 - num / count);
        }

        int a = edge, b = (edge + 1) % 4;
        Point3d va = quad.Vertices[a];
        Point3d vb = quad.Vertices[b];
        bool beforeJunctionPanel = isLong && index == (int)(junction - 1);
        bool afterJunctionPanel = isLong && index == (int)junction;
        if (beforeJunctionPanel || afterJunctionPanel)
        {
            if (forward == beforeJunctionPanel)
            {
                va = (va + pointA) / 2.0;
                vb = (vb * 2 + pointB + PointOnNeighbourEdge(breps, second, secondEdge, 0)) / 4.0;
            }
            else
            {
                va = (va * 2 + pointA + PointOnNeighbourEdge(breps, first, firstEdge, 1)) / 4.0;
                vb = (vb + pointB) / 2.0;
            }
        }
        else
        {
            va = (va + pointA) / 2.0;
            vb = (vb + pointB) / 2.0;
        }

        quad.Vertices[a] = (Point3f)va;
        quad.Vertices[b] = (Point3f)vb;
        stitchedVertices.Add(quad.Vertices[a]);
        stitchedVertices.Add(quad.Vertices[b]);
        return true;
    }

    /// <summary>Moves every group of vertices closer than the tolerance to the group's centroid.</summary>
    private static void AverageCoincidentVertices(Mesh mesh, double tolerance)
    {
        var tree = new RTree();
        for (int i = 0; i < mesh.Vertices.Count; i++)
            tree.Insert(mesh.Vertices[i], i);

        var newPositions = new Dictionary<int, Point3d>();
        for (int i = 0; i < mesh.Vertices.Count; i++)
        {
            if (newPositions.ContainsKey(i))
                continue;
            var group = new List<int>();
            tree.Search(new Sphere(mesh.Vertices[i], tolerance), (sender, args) => group.Add(args.Id));

            Point3d centroid = Point3d.Origin;
            foreach (int index in group)
                centroid += mesh.Vertices[index];
            centroid /= group.Count;
            foreach (int index in group)
                newPositions[index] = centroid;
        }

        foreach (KeyValuePair<int, Point3d> entry in newPositions)
            mesh.Vertices.SetVertex(entry.Key, entry.Value);
    }

    private class Point3dComparer : IEqualityComparer<Point3d>
    {
        private readonly double tolerance;

        public Point3dComparer(double tolerance) { this.tolerance = tolerance; }

        public bool Equals(Point3d x, Point3d y) { return x.DistanceToSquared(y) < tolerance * tolerance; }

        public int GetHashCode(Point3d point)
        {
            int scale = (int)(1 / tolerance);
            int hash = 17;
            hash = hash * 23 + (int)Math.Round(point.X * scale);
            hash = hash * 23 + (int)Math.Round(point.Y * scale);
            hash = hash * 23 + (int)Math.Round(point.Z * scale);
            return hash;
        }
    }

    #endregion

    #region Smoothing

    /// <summary>
    /// Smooths the vertices moved by stitching. The free region grows over neighbouring vertices
    /// with a high Laplacian magnitude or an uneven edge length, then is smoothed with the rest of
    /// the mesh fixed. Faces touching free vertices are marked with color -1.
    /// </summary>
    private Mesh SmoothTransitionRegion(Mesh mesh, List<Point3d> stitchedPoints, List<int> faceColors)
    {
        PlanktonMesh topology = mesh.ToPlanktonMesh();
        int vertexCount = mesh.Vertices.Count;

        var free = new HashSet<int>();
        for (int i = 0; i < vertexCount; i++)
        {
            Point3d vertex = mesh.Vertices[i];
            if (stitchedPoints.Any(point => vertex.DistanceTo(point) < VertexMergeTolerance))
                free.Add(i);
        }

        if (doSmoothing)
        {
            for (int iter = 0; iter < 5; iter++)
            {
                List<double> laplacian = GetLaplacianMagnitudes(mesh);
                List<int> fixedVertices = Enumerable.Range(0, vertexCount).Where(i => !free.Contains(i)).ToList();

                var grown = new HashSet<int>(free);
                int added = 0;
                foreach (int i in fixedVertices)
                {
                    int[] neighbours = topology.Vertices.GetVertexNeighbours(i);
                    if (HasExcessLaplacian(topology, laplacian, free, i, neighbours) || HasShortEdgeToFree(mesh, topology, free, i, neighbours))
                    {
                        grown.Add(i);
                        added++;
                    }
                }
                free = grown;
                if (added == 0)
                    break;

                // A fixed vertex with three or more free neighbours becomes free as well.
                grown = new HashSet<int>(free);
                foreach (int i in fixedVertices)
                {
                    if (topology.Vertices.GetVertexNeighbours(i).Count(free.Contains) >= 3)
                        grown.Add(i);
                }
                free = grown;

                mesh = SmoothSubmesh(mesh, 3, Enumerable.Range(0, vertexCount).Where(i => !free.Contains(i)).ToList());
            }
        }

        foreach (int vertex in free)
        {
            foreach (int halfedge in topology.Vertices.GetHalfedges(vertex))
            {
                int face = topology.Halfedges[halfedge].AdjacentFace;
                if (face != -1)
                    faceColors[face] = -1;
            }
        }
        return mesh;
    }

    /// <summary>
    /// Neighbour on the opposite side of vertex i from neighbours[j] (regular valence-4 layout), or
    /// -1 on the boundary when no boundary neighbour follows.
    /// </summary>
    private static int OppositeNeighbour(PlanktonMesh topology, int i, int[] neighbours, int j)
    {
        int count = neighbours.Length;
        int across = neighbours[(j + 2) % count];
        if (!topology.Vertices.IsBoundary(i))
            return across;
        if (topology.Vertices.IsBoundary(across))
            return across;
        int next = neighbours[(j + 1) % count];
        return topology.Vertices.IsBoundary(next) ? next : -1;
    }

    private bool HasExcessLaplacian(PlanktonMesh topology, List<double> laplacian, HashSet<int> free, int i, int[] neighbours)
    {
        if (!(laplacian[i] > smoothThreshold))
            return false;

        bool touchesFree = false;
        bool exceedsOpposite = true;
        for (int j = 0; j < neighbours.Length; j++)
        {
            if (!free.Contains(neighbours[j]))
                continue;
            touchesFree = true;
            int opposite = OppositeNeighbour(topology, i, neighbours, j);
            if (opposite >= 0 && laplacian[opposite] * 2 > laplacian[i])
                exceedsOpposite = false;
        }
        return touchesFree && exceedsOpposite;
    }

    private static bool HasShortEdgeToFree(Mesh mesh, PlanktonMesh topology, HashSet<int> free, int i, int[] neighbours)
    {
        Point3f vertex = mesh.Vertices[i];
        for (int j = 0; j < neighbours.Length; j++)
        {
            if (!free.Contains(neighbours[j]))
                continue;
            int opposite = OppositeNeighbour(topology, i, neighbours, j);
            if (opposite >= 0 && vertex.DistanceTo(mesh.Vertices[neighbours[j]]) * 1.2 < vertex.DistanceTo(mesh.Vertices[opposite]))
                return true;
        }
        return false;
    }

    /// <summary>Length of the uniform Laplacian vector at every vertex.</summary>
    private static List<double> GetLaplacianMagnitudes(Mesh mesh)
    {
        PlanktonMesh topology = mesh.ToPlanktonMesh();
        Matrix<double> laplacian = BuildUniformLaplacian(topology);

        int n = topology.Vertices.Count;
        var positions = DenseMatrix.Create(n, 3, 0.0);
        for (int i = 0; i < n; i++)
        {
            Point3d vertex = topology.Vertices[i].ToPoint3d();
            positions[i, 0] = vertex.X;
            positions[i, 1] = vertex.Y;
            positions[i, 2] = vertex.Z;
        }

        Matrix<double> result = laplacian * positions;
        var magnitudes = new List<double>();
        for (int i = 0; i < result.RowCount; i++)
            magnitudes.Add(result.Row(i).L2Norm());
        return magnitudes;
    }

    /// <summary>Uniform Laplacian. Boundary vertices use only their two boundary neighbours.</summary>
    private static Matrix<double> BuildUniformLaplacian(PlanktonMesh mesh)
    {
        int count = mesh.Vertices.Count;
        var laplacian = SparseMatrix.Create(count, count, 0.0);
        for (int i = 0; i < count; i++)
        {
            int[] neighbours = mesh.Vertices.GetVertexNeighbours(i);
            bool isBoundary = mesh.Vertices.IsBoundary(i);
            foreach (int neighbour in neighbours)
                laplacian[i, neighbour] = isBoundary ? (mesh.Vertices.IsBoundary(neighbour) ? -0.5 : 0.0) : -1.0 / neighbours.Length;
            laplacian[i, i] = 1;
        }
        return laplacian;
    }

    /// <summary>
    /// Moves the free vertices so that the given power of the Laplacian vanishes there, with all
    /// other vertices fixed (least squares). Only a three-ring neighbourhood of the free vertices is
    /// solved. The mesh is updated in place and returned.
    /// </summary>
    private static Mesh SmoothSubmesh(Mesh mesh, int laplacianPower, List<int> fixedVertices)
    {
        PlanktonMesh topology = mesh.ToPlanktonMesh();
        var fixedSet = new HashSet<int>(fixedVertices);
        List<int> free = Enumerable.Range(0, topology.Vertices.Count).Where(i => !fixedSet.Contains(i)).ToList();
        if (free.Count == 0)
            return mesh;

        // Grow the free vertices by three rings to obtain the local region.
        var region = new List<int>(free);
        var inRegion = new HashSet<int>(free);
        for (int ring = 0; ring < 3; ring++)
        {
            var previous = new HashSet<int>(inRegion);
            foreach (int vertex in region.ToList())
            {
                foreach (int neighbour in topology.Vertices.GetVertexNeighbours(vertex))
                {
                    if (!previous.Contains(neighbour) && neighbour > 0 && inRegion.Add(neighbour))
                        region.Add(neighbour);
                }
            }
        }

        Dictionary<int, int> toSubmesh;
        Mesh subMesh = GetSubmesh(mesh, GetNeighbouringFaces(topology, region), out toSubmesh);
        List<int> freeIndices = free.Select(i => toSubmesh.ContainsKey(i) ? toSubmesh[i] : -1).ToList();
        var freeSet = new HashSet<int>(freeIndices);
        int vertexCount = subMesh.Vertices.Count;
        List<int> fixedIndices = Enumerable.Range(0, vertexCount).Where(i => !freeSet.Contains(i)).ToList();
        if (fixedIndices.Count == 0)
            throw new InvalidOperationException("The smoothing region has no fixed vertices. Reduce the panel length or disable smoothing.");

        Point3d[] vertices = subMesh.Vertices.ToPoint3dArray();
        Matrix<double> laplacian = BuildUniformLaplacian(subMesh.ToPlanktonMesh());
        Matrix<double> system = laplacian;
        for (int k = 1; k < laplacianPower; k++)
            system = system * laplacian;
        system = DenseMatrix.OfMatrix(system);

        // Rows of fixed vertices impose no condition.
        foreach (int i in fixedIndices)
            for (int j = 0; j < vertexCount; j++)
                system[i, j] = 0;

        SparseMatrix freeColumns = SparseMatrix.Create(vertexCount, freeIndices.Count, 0.0);
        SparseMatrix fixedColumns = SparseMatrix.Create(vertexCount, fixedIndices.Count, 0.0);
        for (int i = 0; i < vertexCount; i++)
        {
            for (int c = 0; c < freeIndices.Count; c++)
                if (system[i, freeIndices[c]] != 0.0)
                    freeColumns[i, c] = system[i, freeIndices[c]];
            for (int c = 0; c < fixedIndices.Count; c++)
                if (system[i, fixedIndices[c]] != 0.0)
                    fixedColumns[i, c] = system[i, fixedIndices[c]];
        }

        Matrix<double> transposed = freeColumns.Transpose();
        var cholesky = DenseMatrix.OfMatrix(transposed * freeColumns).Cholesky();
        var solution = new Vector<double>[3];
        for (int axis = 0; axis < 3; axis++)
        {
            var fixedValues = DenseVector.OfEnumerable(fixedIndices.Select(i => vertices[i][axis]));
            Vector<double> rhs = -fixedColumns * fixedValues;
            foreach (int i in fixedIndices)
                rhs[i] = 0;
            solution[axis] = cholesky.Solve(transposed * rhs);
        }

        var smoothed = (Point3d[])vertices.Clone();
        for (int c = 0; c < freeIndices.Count; c++)
            smoothed[freeIndices[c]] = new Point3d(solution[0][c], solution[1][c], solution[2][c]);

        foreach (KeyValuePair<int, int> entry in toSubmesh)
            mesh.Vertices.SetVertex(entry.Key, (Point3f)smoothed[entry.Value]);
        mesh.Normals.ComputeNormals();
        mesh.Compact();
        return mesh;
    }

    private static Mesh GetSubmesh(Mesh mesh, List<int> faceIndices, out Dictionary<int, int> toSubmesh)
    {
        var subMesh = new Mesh();
        toSubmesh = new Dictionary<int, int>();
        foreach (int faceIndex in faceIndices)
        {
            MeshFace face = mesh.Faces[faceIndex];
            int[] corners = face.IsQuad ? new[] { face.A, face.B, face.C, face.D } : new[] { face.A, face.B, face.C };
            var subCorners = new List<int>();
            foreach (int vertex in corners)
            {
                int subIndex;
                if (!toSubmesh.TryGetValue(vertex, out subIndex))
                {
                    subIndex = subMesh.Vertices.Count;
                    toSubmesh[vertex] = subIndex;
                    subMesh.Vertices.Add(mesh.Vertices[vertex]);
                }
                subCorners.Add(subIndex);
            }

            if (subCorners.Count == 3)
                subMesh.Faces.AddFace(subCorners[0], subCorners[1], subCorners[2]);
            else
                subMesh.Faces.AddFace(subCorners[0], subCorners[1], subCorners[2], subCorners[3]);
        }
        subMesh.Normals.ComputeNormals();
        subMesh.Compact();
        return subMesh;
    }

    private static List<int> GetNeighbouringFaces(PlanktonMesh mesh, IEnumerable<int> vertices)
    {
        var faces = new HashSet<int>();
        foreach (int vertex in vertices)
        {
            foreach (int halfedge in mesh.Vertices.GetHalfedges(vertex))
            {
                int face = mesh.Halfedges[halfedge].AdjacentFace;
                if (face != -1)
                    faces.Add(face);
            }
        }
        return faces.ToList();
    }

    #endregion
}