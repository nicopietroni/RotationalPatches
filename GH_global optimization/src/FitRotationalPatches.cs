// r "lib/AutoDiff.dll"
// r "lib/alglib400gpl_net2.dll"

using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using System.Runtime.ExceptionServices;
using System.Threading;
using System.Threading.Tasks;
using AutoDiff;
using Grasshopper.Kernel;
using Rhino.Geometry;

/// <summary>
/// Grasshopper C# script component.
///
/// Fits a rotational patch to each four-sided mesh region. Each patch is a cubic B-spline profile
/// swept along a circular arc. Neighbouring regions are first merged greedily, one pair per
/// iteration, while the merged region can still be fitted within the tolerance.
///
/// The text output reports each merge and the objective values of every fitted patch.
/// </summary>
public class Script_Instance : GH_ScriptInstance
{
    private void RunScript(
        List<Mesh> iPMeshes,
        int iSampleDensity,
        int iNumCtrlPts,
        double mergeThre,
        int maxMergeEdge,
        ref object oBreps,
        ref object oArcs,
        ref object oMergedMeshes)
    {
        if (iSampleDensity < 1 || iNumCtrlPts < 4)
            throw new ArgumentException("Use at least one sample interval and four cubic profile control points.");
        if (iPMeshes == null || iPMeshes.Count == 0 || iPMeshes.Any(mesh => mesh == null || !mesh.IsValid || mesh.Faces.Count == 0))
            throw new ArgumentException("Provide a non-empty list of valid mesh regions, each with a four-sided outer boundary.");
        if (!Rhino.RhinoMath.IsValidDouble(mergeThre) || mergeThre < 0 || maxMergeEdge < 0)
            throw new ArgumentException("The merge tolerance and maximum merge count must be nonnegative.");

        profileControlCount = iNumCtrlPts;
        sampleDensity = iSampleDensity;
        documentTolerance = Rhino.RhinoDoc.ActiveDoc != null ? Rhino.RhinoDoc.ActiveDoc.ModelAbsoluteTolerance : 0.001;
        boundaryCache = new Dictionary<Mesh, RegionBoundary>();
        var knownFits = new Dictionary<Mesh, PatchFit>();

        using (fitters = new ThreadLocal<PatchFitter>(() => new PatchFitter(this)))
        {
            List<Mesh> regions = MergeRegions(iPMeshes.ToList(), mergeThre * mergeThre, maxMergeEdge, knownFits);

            // Merged regions were already fitted as merge candidates; fit only the others.
            List<Mesh> unfitted = regions.Where(region => !knownFits.ContainsKey(region)).ToList();
            PatchFit[] newFits = FitRegions(unfitted);
            for (int i = 0; i < unfitted.Count; i++)
                knownFits[unfitted[i]] = newFits[i];

            var breps = new Brep[regions.Count];
            for (int i = 0; i < regions.Count; i++)
            {
                PatchFit fit = knownFits[regions[i]];
                breps[i] = ReconstructPatch(fit.Controls);
                Print("Patch " + i + ": " + fit);
            }

            oBreps = breps;
            oArcs = breps.Select(brep => (Curve)brep.Edges[0].ToNurbsCurve()).ToArray();
            oMergedMeshes = regions;
        }
    }

    #region Fields and constants

    // Fit independent regions on several threads. Set to false to fit them one after another.
    private const bool UseParallelFitting = true;

    private const int MaxOptimizationIterations = 50;
    private const double ClosenessWeight = 1.0;
    private const double FairnessWeight = 0.1;
    private const double PointTolerance = 1e-3;
    private const double AdjacencyTolerance = 1 / 35.0;

    private static readonly Func<Term, Term> Acos = UnaryFunc.Factory(
        a => Math.Acos(Math.Max(-1 + 1e-15, Math.Min(a, 1 - 1e-15))),
        a => -1.0 / Math.Sqrt(Math.Max(1 - a * a, 1e-15)));
    private static readonly Func<Term, Term> Sin = UnaryFunc.Factory(Math.Sin, Math.Cos);
    private static readonly Func<Term, Term> Cos = UnaryFunc.Factory(Math.Cos, a => -Math.Sin(a));

    // Settings of the current solve. They are read-only while patches are fitted.
    private int profileControlCount;
    private int sampleDensity;
    private double documentTolerance;

    private ThreadLocal<PatchFitter> fitters;
    private Dictionary<Mesh, RegionBoundary> boundaryCache;

    // Connectivity of the current regions.
    private int patchCount;
    private RegionBoundary[] boundaries;
    private PatchAdjacency[] adjacency;

    private int ControlsPerPatch { get { return profileControlCount + 3; } }
    private int VariablesPerPatch { get { return ControlsPerPatch * 3; } }

    /// <summary>The four sides of a region's outer boundary. Side e runs from corner e to corner e + 1.</summary>
    private sealed class RegionBoundary
    {
        public readonly Curve[] Sides = new Curve[4];
        public readonly Point3d[] Corners = new Point3d[4];
        public readonly Point3d[] Midpoints = new Point3d[4];
        public readonly Polyline[] Polylines = new Polyline[4];
        public readonly BoundingBox[] SearchBoxes = new BoundingBox[4];  // side bounding box grown by the adjacency tolerance
    }

    /// <summary>Neighbourhood of one region. Every array is indexed by the region edge (0-3).</summary>
    private sealed class PatchAdjacency
    {
        // Adjacent region per edge, -1 on an open edge. A long edge of a T-junction has two entries.
        public readonly List<int>[] Neighbour = new List<int>[4];
        // Matching edge index on each neighbour.
        public readonly List<int>[] NeighbourEdge = new List<int>[4];
        // True when the edge was matched from the neighbour's side.
        public readonly bool[] IsAttached = new bool[4];
        // Number of region corners meeting at each corner: 1 open corner, 2 boundary or T-junction, 3+ interior.
        public readonly double[] Valence = new double[4];

        public PatchAdjacency()
        {
            for (int e = 0; e < 4; e++)
            {
                Neighbour[e] = new List<int> { -1 };
                NeighbourEdge[e] = new List<int> { -1 };
            }
        }
    }

    private sealed class ObjectiveTerms
    {
        public double Closeness, Fairness, Total;

        public override string ToString()
        {
            return string.Format(CultureInfo.InvariantCulture,
                "E_total = {0:F6}; E_close = {1:F6}; E_fair = {2:F6}", Total, Closeness, Fairness);
        }
    }

    private sealed class PatchFit
    {
        public List<Point3d> Controls;
        public double FitError;   // mean squared distance between patch samples and their targets
        public ObjectiveTerms Terms;

        public override string ToString()
        {
            return string.Format(CultureInfo.InvariantCulture, "E_fit = {0:F6} (RMS {1:F6}); {2}", FitError, Math.Sqrt(FitError), Terms);
        }
    }

    private sealed class MergeCandidate
    {
        public Mesh Joined;
        public PatchFit Fit;
    }

    #endregion

    #region Region merging

    /// <summary>
    /// Repeatedly merges the pair of neighbouring regions with the lowest fit error below
    /// <paramref name="maxError"/>. Unmerged regions keep their order and the merged region is
    /// appended. Unmerged regions are reused unchanged, so each pair is fitted only once. Pairs
    /// that are new in an iteration are fitted together, in parallel when enabled.
    /// </summary>
    private List<Mesh> MergeRegions(List<Mesh> regions, double maxError, int maxMerges, Dictionary<Mesh, PatchFit> knownFits)
    {
        var candidates = new Dictionary<Tuple<Mesh, Mesh>, MergeCandidate>();

        for (int merge = 1; merge <= maxMerges; merge++)
        {
            // Eligible pairs in visiting order. The order decides ties.
            var eligible = new List<int[]>();
            if (regions.Count > 2)
            {
                BuildConnectivity(regions);
                for (int p = 0; p < patchCount; p++)
                {
                    for (int e = 0; e < 4; e++)
                    {
                        int neighbour;
                        if (CanMergeAcross(p, e, out neighbour))
                            eligible.Add(new[] { p, neighbour });
                    }
                }
            }

            List<Tuple<Mesh, Mesh>> newPairs = eligible
                .Select(pair => Tuple.Create(regions[pair[0]], regions[pair[1]]))
                .Distinct()
                .Where(pair => !candidates.ContainsKey(pair))
                .ToList();
            List<Mesh> joined = newPairs.Select(pair => JoinMeshes(pair.Item1, pair.Item2)).ToList();
            PatchFit[] fits = FitRegions(joined);
            for (int k = 0; k < newPairs.Count; k++)
                candidates[newPairs[k]] = new MergeCandidate { Joined = joined[k], Fit = fits[k] };

            int bestFirst = -1, bestSecond = -1;
            MergeCandidate best = null;
            foreach (int[] pair in eligible)
            {
                MergeCandidate candidate = candidates[Tuple.Create(regions[pair[0]], regions[pair[1]])];
                if (candidate.Fit.FitError < maxError && (best == null || candidate.Fit.FitError < best.Fit.FitError))
                {
                    best = candidate;
                    bestFirst = pair[0];
                    bestSecond = pair[1];
                }
            }

            if (best == null)
            {
                Print("No more regions to merge.");
                break;
            }

            Print(string.Format(CultureInfo.InvariantCulture, "Merge {0}: regions {1} + {2}; E_fit = {3:F6} (RMS {4:F6})",
                merge, bestFirst, bestSecond, best.Fit.FitError, Math.Sqrt(best.Fit.FitError)));

            Mesh first = regions[bestFirst];
            Mesh second = regions[bestSecond];
            regions = regions.Where((region, k) => k != bestFirst && k != bestSecond).ToList();
            regions.Add(best.Joined);
            knownFits[best.Joined] = best.Fit;

            // Pairs involving the merged regions can no longer occur.
            foreach (Tuple<Mesh, Mesh> stale in candidates.Keys.Where(key => key.Item1 == first || key.Item2 == first
                || key.Item1 == second || key.Item2 == second).ToList())
                candidates.Remove(stale);
        }
        return regions;
    }

    /// <summary>
    /// Whether the region may merge with its neighbour across this edge, so that the result is
    /// still a four-sided region without new T-junctions. Each pair is visited once.
    /// </summary>
    private bool CanMergeAcross(int patch, int edge, out int neighbour)
    {
        neighbour = adjacency[patch].Neighbour[edge][0];
        if (neighbour < patch)
            return false;
        int neighbourEdge = adjacency[patch].NeighbourEdge[edge][0];

        // The shared edge must not be part of a T-junction.
        if (IsLongEdge(patch, edge) || IsLongEdge(neighbour, neighbourEdge))
            return false;

        // Both ends of the shared edge must be regular boundary (2) or interior (4) vertices.
        if (!IsRegularValence(adjacency[patch].Valence[edge]) || !IsRegularValence(adjacency[patch].Valence[(edge + 1) % 4]))
            return false;

        // Both regions must touch the same T-junction neighbours.
        List<int> tJunctions = GetAdjacentTJunctions(patch, edge);
        List<int> neighbourTJunctions = GetAdjacentTJunctions(neighbour, neighbourEdge);
        if (!tJunctions.All(neighbourTJunctions.Contains) || !neighbourTJunctions.All(tJunctions.Contains))
            return false;

        // A side edge on a long edge would leave that long edge with three segments after merging.
        return !IsLongEdge(patch, (edge + 1) % 4) && !IsLongEdge(patch, (edge + 3) % 4)
            && !IsLongEdge(neighbour, (neighbourEdge + 1) % 4) && !IsLongEdge(neighbour, (neighbourEdge + 3) % 4);
    }

    private static bool IsRegularValence(double valence)
    {
        return valence == 2 || valence == 4;
    }

    /// <summary>Neighbours across the two side edges of this edge that lie on a long T-junction edge.</summary>
    private List<int> GetAdjacentTJunctions(int patch, int edge)
    {
        var result = new List<int>();
        foreach (int side in new[] { (edge + 3) % 4, (edge + 1) % 4 })
        {
            int neighbour = adjacency[patch].Neighbour[side][0];
            int neighbourEdge = adjacency[patch].NeighbourEdge[side][0];
            if (neighbour > 0 && IsLongEdge(neighbour, neighbourEdge))
                result.Add(neighbour);
        }
        return result;
    }

    private static Mesh JoinMeshes(Mesh a, Mesh b)
    {
        var joined = new Mesh();
        joined.Append(a);
        joined.Append(b);
        return joined;
    }

    /// <summary>Fits every region. Each region must be a separate mesh object.</summary>
    private PatchFit[] FitRegions(IList<Mesh> regions)
    {
        var fits = new PatchFit[regions.Count];
        if (!UseParallelFitting || regions.Count < 2)
        {
            for (int i = 0; i < regions.Count; i++)
                fits[i] = fitters.Value.Fit(regions[i]);
            return fits;
        }

        try
        {
            Parallel.For(0, regions.Count, i => fits[i] = fitters.Value.Fit(regions[i]));
        }
        catch (AggregateException ex)
        {
            ExceptionDispatchInfo.Capture(ex.Flatten().InnerExceptions[0]).Throw();
        }
        return fits;
    }

    #endregion

    #region Region connectivity

    private void BuildConnectivity(List<Mesh> regions)
    {
        patchCount = regions.Count;
        boundaries = regions.Select(GetRegionBoundary).ToArray();

        adjacency = new PatchAdjacency[patchCount];
        for (int p = 0; p < patchCount; p++)
            adjacency[p] = new PatchAdjacency();

        for (int p = 0; p < patchCount; p++)
            for (int e = 0; e < 4; e++)
                FindEdgeNeighbour(p, e);

        for (int p = 0; p < patchCount; p++)
        {
            for (int c = 0; c < 4; c++)
            {
                int valence = 0;
                for (int q = 0; q < patchCount; q++)
                    for (int d = 0; d < 4; d++)
                        if (boundaries[q].Corners[d].DistanceTo(boundaries[p].Corners[c]) < PointTolerance)
                            valence++;
                adjacency[p].Valence[c] = valence;
            }
        }
    }

    /// <summary>Boundary of a region, computed once per mesh and reused while the region is unchanged.</summary>
    private RegionBoundary GetRegionBoundary(Mesh region)
    {
        RegionBoundary boundary;
        if (boundaryCache.TryGetValue(region, out boundary))
            return boundary;

        boundary = new RegionBoundary();
        List<Curve> sides = SplitMeshBoundary(region);
        for (int e = 0; e < 4; e++)
        {
            Polyline polyline;
            if (!sides[e].TryGetPolyline(out polyline))
                throw new ArgumentException("A mesh region side could not be read as a polyline.");
            BoundingBox box = polyline.BoundingBox;
            box.Inflate(AdjacencyTolerance);

            boundary.Sides[e] = sides[e];
            boundary.Corners[e] = sides[e].PointAtStart;
            boundary.Midpoints[e] = sides[e].PointAtNormalizedLength(0.5);
            boundary.Polylines[e] = polyline;
            boundary.SearchBoxes[e] = box;
        }
        boundaryCache[region] = boundary;
        return boundary;
    }

    /// <summary>
    /// Finds the region edge that contains both ends and the midpoint of the given edge. This also
    /// handles a short edge lying on a longer edge (T-junction).
    /// </summary>
    private void FindEdgeNeighbour(int face, int edge)
    {
        if (adjacency[face].IsAttached[edge])
            return;

        Point3d start = boundaries[face].Corners[edge];
        Point3d end = boundaries[face].Corners[(edge + 1) % 4];
        Point3d mid = boundaries[face].Midpoints[edge];

        for (int other = 0; other < patchCount; other++)
        {
            if (other == face)
                continue;
            RegionBoundary otherBoundary = boundaries[other];
            for (int otherEdge = 0; otherEdge < 4; otherEdge++)
            {
                // Cheap rejection: all three points must lie within the tolerance of the side.
                BoundingBox box = otherBoundary.SearchBoxes[otherEdge];
                if (!box.Contains(start) || !box.Contains(end) || !box.Contains(mid))
                    continue;

                Polyline side = otherBoundary.Polylines[otherEdge];
                if (!IsNear(side.ClosestPoint(start), start, AdjacencyTolerance)
                    || !IsNear(side.ClosestPoint(end), end, AdjacencyTolerance)
                    || !IsNear(side.ClosestPoint(mid), mid, AdjacencyTolerance))
                    continue;

                adjacency[face].Neighbour[edge][0] = other;
                adjacency[face].NeighbourEdge[edge][0] = otherEdge;
                RecordOnNeighbour(face, edge, other, otherEdge, start, end);
                return;
            }
        }
    }

    /// <summary>
    /// Records this edge on the neighbour. On a long edge, the neighbour at its start takes the
    /// first entry and the neighbour at its end the second.
    /// </summary>
    private void RecordOnNeighbour(int face, int edge, int other, int otherEdge, Point3d start, Point3d end)
    {
        PatchAdjacency neighbour = adjacency[other];
        neighbour.IsAttached[otherEdge] = true;

        Curve side = boundaries[other].Sides[otherEdge];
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

    private static bool IsNear(Point3d a, Point3d b, double tolerance) { return a.DistanceTo(b) < tolerance; }
    private static bool IsFar(Point3d a, Point3d b, double tolerance) { return a.DistanceTo(b) > tolerance; }

    private bool IsLongEdge(int patch, int edge) { return adjacency[patch].Neighbour[edge].Count > 1; }

    #endregion

    #region Mesh region boundary

    /// <summary>Splits the outer boundary of a mesh region at its four sharpest turns.</summary>
    private List<Curve> SplitMeshBoundary(Mesh mesh)
    {
        Polyline[] nakedEdges = mesh.GetNakedEdges();
        if (nakedEdges == null || nakedEdges.Length == 0)
            throw new ArgumentException("Each input region needs a four-sided outer boundary.");

        Curve[] joined = Curve.JoinCurves(nakedEdges.Select(pl => (Curve)pl.ToNurbsCurve()), documentTolerance);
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
    /// Orders the corners and sides of a mesh region to match the vertex order of the patch,
    /// allowing for a flipped orientation. Each side starts at the corner with the same index.
    /// </summary>
    private void AlignMeshBoundaries(Brep patch, Mesh region, out Point3d[] corners, out Curve[] sides)
    {
        List<Curve> splitSides = SplitMeshBoundary(region);
        Point3d[] splitCorners = splitSides.Take(4).Select(side => side.PointAtStart).ToArray();
        Point3d[] reversedCorners = splitCorners.Reverse().ToArray();
        Curve[] reversedSides = splitSides.Take(4).Reverse().ToArray();

        int bestShift = -1;
        bool bestIsReversed = false;
        double bestCost = double.PositiveInfinity;
        for (int shift = 0; shift < 4; shift++)
        {
            double cost = CornerMatchCost(patch, splitCorners, shift);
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
                corners[i] = splitCorners[(i + bestShift) % 4];
                sides[i] = splitSides[(i + bestShift) % 4];
            }
        }

        for (int i = 0; i < 4; i++)
        {
            if (sides[i].PointAtStart.DistanceTo(corners[i]) > PointTolerance)
                sides[i].Reverse();
        }
    }

    private static double CornerMatchCost(Brep patch, Point3d[] corners, int shift)
    {
        double cost = 0;
        for (int j = 0; j < 4; j++)
            cost += patch.Vertices[j].Location.DistanceToSquared(corners[(j + shift) % 4]);
        return cost;
    }

    #endregion

    #region Patch fitting

    /// <summary>
    /// Fits patches to regions. One fitter per thread owns its compiled objective terms and the
    /// state of the region being fitted, so fitters can run in parallel.
    /// </summary>
    private sealed class PatchFitter
    {
        private readonly Script_Instance owner;
        private readonly ICompiledTerm closenessTerm;
        private readonly ICompiledTerm fairnessTerm;

        private Mesh targetMesh;
        private Point3d[] regionCorners;   // ordered like the patch vertices
        private Curve[] regionSides;
        private ObjectiveTerms lastObjective;

        public PatchFitter(Script_Instance owner)
        {
            this.owner = owner;
            closenessTerm = owner.BuildClosenessTerm();
            fairnessTerm = owner.BuildProfileFairnessTerm();
        }

        /// <summary>
        /// Fits a patch to one region. Two adjacent region sides are tried as the arc in turn,
        /// with the other as the profile; the fit with the smaller error is kept.
        /// </summary>
        public PatchFit Fit(Mesh region)
        {
            targetMesh = region;
            List<Curve> sides = owner.SplitMeshBoundary(region);
            Curve first = sides[0];
            Curve second = sides[1];

            PatchFit firstAsArc = FitWithArc(first, second);
            PatchFit secondAsArc = FitWithArc(second, first);
            return firstAsArc.FitError <= secondAsArc.FitError ? firstAsArc : secondAsArc;
        }

        private PatchFit FitWithArc(Curve arc, Curve profile)
        {
            List<Point3d> controls = owner.GetProfileAndArcControls(arc, profile);
            owner.AlignMeshBoundaries(owner.ReconstructPatch(controls), targetMesh, out regionCorners, out regionSides);
            ObjectiveTerms terms = OptimizePatch(ref controls);
            return new PatchFit { Controls = controls, FitError = MeasureFitError(controls), Terms = terms };
        }

        private ObjectiveTerms OptimizePatch(ref List<Point3d> controls)
        {
            double[] x = new double[controls.Count * 3];
            for (int i = 0; i < controls.Count; i++)
            {
                x[3 * i] = controls[i].X;
                x[3 * i + 1] = controls[i].Y;
                x[3 * i + 2] = controls[i].Z;
            }

            alglib.mincgstate state;
            alglib.mincgreport report;
            alglib.mincgcreate(x.Length, x, out state);
            alglib.mincgsetcond(state, 0, 0, 0, MaxOptimizationIterations);
            alglib.mincgoptimize(state, EvaluatePatchObjective, null, null);
            alglib.mincgresults(state, out x, out report);

            controls = ToPoints(x);

            // Evaluate once more so the reported terms belong to the returned solution.
            double total = 0;
            EvaluatePatchObjective(x, ref total, new double[x.Length], null);
            return lastObjective;
        }

        private void EvaluatePatchObjective(double[] x, ref double func, double[] grad, object obj)
        {
            List<Tuple<Point3d, Point3d>> samples = SampleWithTargets(ToPoints(x));
            var input = new double[x.Length + samples.Count * 3];
            Array.Copy(x, input, x.Length);
            for (int s = 0; s < samples.Count; s++)
            {
                Point3d target = samples[s].Item2;
                input[x.Length + 3 * s] = target.X;
                input[x.Length + 3 * s + 1] = target.Y;
                input[x.Length + 3 * s + 2] = target.Z;
            }

            Tuple<double[], double> closeness = closenessTerm.Differentiate(input);
            Tuple<double[], double> fairness = fairnessTerm.Differentiate(x);
            for (int k = 0; k < x.Length; k++)
                grad[k] = closeness.Item1[k] * ClosenessWeight + fairness.Item1[k] * FairnessWeight;

            var terms = new ObjectiveTerms { Closeness = closeness.Item2, Fairness = fairness.Item2 };
            terms.Total = terms.Closeness * ClosenessWeight + terms.Fairness * FairnessWeight;
            func = terms.Total;
            lastObjective = terms;
        }

        /// <summary>Mean squared distance between the patch samples and their targets.</summary>
        private double MeasureFitError(IList<Point3d> controls)
        {
            List<Tuple<Point3d, Point3d>> samples = SampleWithTargets(controls);
            return samples.Sum(pair => pair.Item1.DistanceToSquared(pair.Item2)) / samples.Count;
        }

        /// <summary>
        /// Grid of (sample, target) pairs on the patch. Corner samples go to the region corners, side
        /// samples to the closest point on the matching region side and interior samples to the mesh.
        /// </summary>
        private List<Tuple<Point3d, Point3d>> SampleWithTargets(IList<Point3d> controls)
        {
            int d = owner.sampleDensity;
            Surface surface = owner.ReconstructPatch(controls).Faces[0].ToNurbsSurface();
            Interval uDomain = surface.Domain(0);
            Interval vDomain = surface.Domain(1);

            var samples = new List<Tuple<Point3d, Point3d>>((d + 1) * (d + 1));
            for (int i = 0; i <= d; i++)
            {
                for (int j = 0; j <= d; j++)
                {
                    Point3d sample = surface.PointAt(uDomain.T0 + i * (uDomain.Length / d), vDomain.T0 + j * (vDomain.Length / d));
                    samples.Add(Tuple.Create(sample, SampleTarget(i, j, sample)));
                }
            }
            return samples;
        }

        private Point3d SampleTarget(int i, int j, Point3d sample)
        {
            int d = owner.sampleDensity;
            if (i == 0)
            {
                if (j == 0) return regionCorners[0];
                if (j == d) return regionCorners[3];
                return ClosestPointOnCurve(regionSides[3], sample);
            }
            if (i == d)
            {
                if (j == 0) return regionCorners[1];
                if (j == d) return regionCorners[2];
                return ClosestPointOnCurve(regionSides[1], sample);
            }
            if (j == 0) return ClosestPointOnCurve(regionSides[0], sample);
            if (j == d) return ClosestPointOnCurve(regionSides[2], sample);
            return targetMesh.ClosestPoint(sample);
        }
    }

    /// <summary>Profile control points (rebuilt as a cubic B-spline) followed by start, middle and end of the arc.</summary>
    private List<Point3d> GetProfileAndArcControls(Curve arc, Curve profile)
    {
        NurbsCurve rebuilt = profile.Rebuild(profileControlCount, 3, true);
        if (rebuilt == null)
            throw new InvalidOperationException("Could not rebuild a region side as the patch profile.");

        if (arc.PointAtStart.DistanceTo(rebuilt.PointAtEnd) < PointTolerance)
        {
            rebuilt.Reverse();
        }
        else if (arc.PointAtEnd.DistanceTo(rebuilt.PointAtStart) < PointTolerance)
        {
            arc.Reverse();
        }
        else if (arc.PointAtEnd.DistanceTo(rebuilt.PointAtEnd) < PointTolerance)
        {
            arc.Reverse();
            rebuilt.Reverse();
        }

        List<Point3d> controls = rebuilt.Points.Select(cp => cp.Location).ToList();
        controls.Add(arc.PointAtStart);
        controls.Add(arc.PointAtNormalizedLength(0.5));
        controls.Add(arc.PointAtEnd);
        return controls;
    }

    private static Point3d ClosestPointOnCurve(Curve curve, Point3d point)
    {
        double t;
        curve.ClosestPoint(point, out t);
        return curve.PointAt(t);
    }

    private static List<Point3d> ToPoints(double[] x)
    {
        var points = new List<Point3d>(x.Length / 3);
        for (int i = 0; i < x.Length; i += 3)
            points.Add(new Point3d(x[i], x[i + 1], x[i + 2]));
        return points;
    }

    #endregion

    #region Patch geometry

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

    #region Objective terms (AutoDiff)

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

    /// <summary>
    /// Squared distances between a grid of patch samples and target points.
    /// Inputs: patch control coordinates, then (sampleDensity + 1)^2 target points.
    /// </summary>
    private ICompiledTerm BuildClosenessTerm()
    {
        int sampleCount = (sampleDensity + 1) * (sampleDensity + 1);
        Variable[] variables = CreateVariables(VariablesPerPatch + sampleCount * 3);
        var profile = new Variable[profileControlCount * 3];
        Array.Copy(variables, profile, profile.Length);

        int arcOffset = profileControlCount * 3;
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
        TVec axis = Normalize(normal);

        Term error = 0;
        int s = 0;
        for (int i = 0; i <= sampleDensity; i++)
        {
            for (int j = 0; j <= sampleDensity; j++, s++)
            {
                double u = i / (double)sampleDensity;
                double v = j * (profileControlCount - 3) / (double)sampleDensity;
                TVec radial = EvaluateCubicProfile(profile, v) - center;
                TVec point = center + Rotate(radial, axis, arcAngle * u);
                error += (point - PointAt(variables, VariablesPerPatch + 3 * s)).NormSquared;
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

    #endregion
}