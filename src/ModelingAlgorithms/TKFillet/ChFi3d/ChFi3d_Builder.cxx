// Created on: 1993-11-18
// Created by: Isabelle GRIGNON
// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2014 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.
//
// Alternatively, this file may be used under the terms of Open CASCADE
// commercial license or contractual agreement.

#include <Message_ProgressScope.hxx>
#include <Adaptor2d_Curve2d.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <Blend_FuncInv.hxx>
#include <BRepBlend_Line.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <BRepTopAdaptor_TopolTool.hxx>
#include <BRep_Tool.hxx>
#include <ChFi3d_Builder.hxx>
#include <ChFi3d_Builder_0.hxx>
#include <ChFiDS_CommonPoint.hxx>
#include <ChFiDS_SurfData.hxx>
#include <NCollection_Sequence.hxx>
#include <NCollection_HSequence.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <ChFiDS_Stripe.hxx>
#include <NCollection_List.hxx>
#include <ChFiDS_Spine.hxx>
#include <Geom2d_Curve.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GProp_GProps.hxx>
#include <gp_Pnt2d.hxx>
#include <Precision.hxx>
#include <ShapeFix.hxx>
#include <Standard_ErrorHandler.hxx>
#include <Standard_Failure.hxx>
#include <Standard_NotImplemented.hxx>
#include <Standard_Integer.hxx>
#include <NCollection_Map.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp_Explorer.hxx>
#include <TopExp.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopOpeBRepBuild_HBuilder.hxx>
#include <TopOpeBRepDS_Curve.hxx>
#include <TopOpeBRepDS_CurveExplorer.hxx>
#include <TopOpeBRepDS_CurvePointInterference.hxx>
#include <TopOpeBRepDS_DataStructure.hxx>
#include <TopOpeBRepDS_HDataStructure.hxx>
#include <TopOpeBRepDS_Interference.hxx>
#include <TopOpeBRepDS_PointIterator.hxx>

#include <algorithm>
#include <vector>
#include <Bnd_Box2d.hxx>
#include <BndLib_Add2dCurve.hxx>
#include <NCollection_DataMap.hxx>
#include <cstring>
#include <BRepLib.hxx>
#include <GeomLib_IsPlanarSurface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Plane.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Wire.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GeomProjLib.hxx>

#ifdef OCCT_DEBUG
  #include <OSD_Chronometer.hxx>

// variables for performances

OSD_Chronometer cl_total, cl_extent, cl_perfsetofsurf, cl_perffilletonvertex, cl_filds,
  cl_reconstruction, cl_setregul, cl_perform1corner, cl_perform2corner, cl_performatend,
  cl_perform3corner, cl_performmore3corner;

Standard_EXPORT double t_total, t_extent, t_perfsetofsurf, t_perffilletonvertex, t_filds,
  t_reconstruction, t_setregul, t_perfsetofkgen, t_perfsetofkpart, t_makextremities, t_performatend,
  t_startsol, t_performsurf, t_perform1corner, t_perform2corner, t_perform3corner,
  t_performmore3corner, t_batten, t_inter, t_sameinter, t_same, t_plate, t_approxplate,
  t_t2cornerinit, t_perf2cornerbyinter, t_chfikpartcompdata, t_cheminement, t_remplissage,
  t_t3cornerinit, t_spherique, t_torique, t_notfilling, t_filling, t_sameparam, t_computedata,
  t_completedata, t_t2cornerDS, t_t3cornerDS;

extern void ChFi3d_InitChron(OSD_Chronometer& ch);
extern void ChFi3d_ResultChron(OSD_Chronometer& ch, double& time);
extern bool ChFi3d_GettraceCHRON();
#endif

//=================================================================================================

static void CompleteDS(TopOpeBRepDS_DataStructure& DStr, const TopoDS_Shape& S)
{
  ChFiDS_Map MapEW, MapFS;
  MapEW.Fill(S, TopAbs_EDGE, TopAbs_WIRE);
  MapFS.Fill(S, TopAbs_FACE, TopAbs_SHELL);

  TopExp_Explorer ExpE;
  for (ExpE.Init(S, TopAbs_EDGE); ExpE.More(); ExpE.Next())
  {
    const TopoDS_Edge& E       = TopoDS::Edge(ExpE.Current());
    bool               hasgeom = DStr.HasGeometry(E);
    if (hasgeom)
    {
      const NCollection_List<TopoDS_Shape>&    WireListAnc = MapEW(E);
      NCollection_List<TopoDS_Shape>::Iterator itaW(WireListAnc);
      while (itaW.More())
      {
        const TopoDS_Shape& WireAnc = itaW.Value();
        DStr.AddShape(WireAnc);
        itaW.Next();
      }
    }
  }

  TopExp_Explorer ExpF;
  for (ExpF.Init(S, TopAbs_FACE); ExpF.More(); ExpF.Next())
  {
    const TopoDS_Face& F       = TopoDS::Face(ExpF.Current());
    bool               hasgeom = DStr.HasGeometry(F);
    if (hasgeom)
    {
      const NCollection_List<TopoDS_Shape>&    ShellListAnc = MapFS(F);
      NCollection_List<TopoDS_Shape>::Iterator itaS(ShellListAnc);
      while (itaS.More())
      {
        const TopoDS_Shape& ShellAnc = itaS.Value();
        DStr.AddShape(ShellAnc);
        itaS.Next();
      }
    }
  }

  // set the range on the DS Curves
  for (int ic = 1; ic <= DStr.NbCurves(); ic++)
  {
    const NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& LI =
      DStr.CurveInterferences(ic);
    TopOpeBRepDS_PointIterator it(LI);
    if (!it.More())
    {
      continue;
    }

    double parmin = it.Parameter(), parmax = parmin;
    for (it.Next(); it.More(); it.Next())
    {
      double par = it.Parameter();
      parmin     = std::min(parmin, par);
      parmax     = std::max(parmax, par);
    }
    DStr.ChangeCurve(ic).SetRange(parmin, parmax);
  }
}

//=================================================================================================

ChFi3d_Builder::~ChFi3d_Builder() = default;

//=================================================================================================

void ChFi3d_Builder::ExtentAnalyse()
{
  int nbedges, nbs;
  for (int iv = 1; iv <= myVDataMap.Extent(); iv++)
  {
    nbs                      = myVDataMap(iv).Extent();
    const TopoDS_Vertex& Vtx = myVDataMap.FindKey(iv);
    // nbedges = ChFi3d_NumberOfEdges(Vtx, myVEMap);
    nbedges = ChFi3d_NumberOfSharpEdges(Vtx, myVEMap, myEFMap);
    switch (nbs)
    {
      case 1:
        ExtentOneCorner(Vtx, myVDataMap.FindFromIndex(iv).First());
        break;
      case 2:
        if (nbedges <= 3)
        {
          ExtentTwoCorner(Vtx, myVDataMap.FindFromIndex(iv));
        }
        break;
      case 3:
        if (nbedges <= 3)
        {
          ExtentThreeCorner(Vtx, myVDataMap.FindFromIndex(iv));
        }
        break;
      default:
        break;
    }
  }
}

//=================================================================================================

//! how many edges of the shells of theShape bound one face only, seams and degenerated edges aside
static int ChFi3d_FreeEdges(const TopoDS_Shape& theShape)
{
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEdgeFaces;
  TopExp::MapShapesAndAncestors(theShape, TopAbs_EDGE, TopAbs_FACE, anEdgeFaces);
  int aFree = 0;
  for (int i = 1; i <= anEdgeFaces.Extent(); ++i)
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeFaces.FindKey(i));
    if (BRep_Tool::Degenerated(anEdge) || anEdgeFaces(i).Extent() != 1)
    {
      continue;
    }
    if (!BRep_Tool::IsClosed(anEdge, TopoDS::Face(anEdgeFaces(i).First())))
    {
      ++aFree;
    }
  }
  return aFree;
}

//=================================================================================================

//! whether theResult of a blend of theInput holds together: no plane face of no or negative area (a
//! face laid inside out where blends met across a face they ate whole: a step rounded 4 gave its
//! wall -80 mm^2), no wire whose edges sum to less than the confusion (the four edges of two ulp a
//! cube of 10 rounded 5 on its top edges left at one vertex), and, where theInput is closed, no edge
//! bounding one face only. Both bounds are the confusion, not the tolerance of the blend: a single
//! chamfer of 1.5 on a frame left four plane slivers of 2.0e-10 mm^2 in wires of 6.8e-5 mm, sound and
//! closed, and was refused by a bound of the tolerance squared
static bool ChFi3d_ResultHolds(const TopoDS_Shape& theInput, const TopoDS_Shape& theResult)
{
  const double aLeast = Precision::Confusion();
  // a face of theInput standing in theResult as it was is not judged: what it holds it held before
  // the blend, and a strip of no area left on a body by an earlier operation refused every blend of
  // that body wherever its edges ran
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> anOwn;
  for (TopExp_Explorer anEx(theInput, TopAbs_FACE); anEx.More(); anEx.Next())
  {
    anOwn.Add(anEx.Current());
  }
  for (TopExp_Explorer aFaceExp(theResult, TopAbs_FACE); aFaceExp.More(); aFaceExp.Next())
  {
    const TopoDS_Face& aFace = TopoDS::Face(aFaceExp.Current());
    if (anOwn.Contains(aFace))
    {
      continue;
    }
    if (BRepAdaptor_Surface(aFace, false).GetType() == GeomAbs_Plane)
    {
      GProp_GProps aProps;
      BRepGProp::SurfaceProperties(aFace, aProps);
      if (aProps.Mass() <= aLeast * aLeast)
      {
        return false;
      }
    }
    for (TopExp_Explorer aWireExp(aFace, TopAbs_WIRE); aWireExp.More(); aWireExp.Next())
    {
      double aLength = 0.0;
      for (TopExp_Explorer anEdgeExp(aWireExp.Current(), TopAbs_EDGE); anEdgeExp.More();
           anEdgeExp.Next())
      {
        const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeExp.Current());
        if (!BRep_Tool::Degenerated(anEdge))
        {
          aLength += GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(anEdge));
        }
        if (aLength >= aLeast)
        {
          break;
        }
      }
      if (aLength < aLeast)
      {
        return false;
      }
    }
  }
  // a sheet or an open shell has edges bounding one face, and a blend ending on them adds the ends
  // of its own: only a body closed before is held to staying closed
  return ChFi3d_FreeEdges(theInput) > 0 || ChFi3d_FreeEdges(theResult) == 0;
}

//=================================================================================================

//! whether theOther runs along theEdge within theTol: its two ends and three points between them
//! lie on the curve of theEdge
static bool ChFi3d_RunsAlong(const TopoDS_Edge& theOther, const TopoDS_Edge& theEdge, const double theTol)
{
  double                        aFirst = 0.0, aLast = 0.0;
  const occ::handle<Geom_Curve> aCurve = BRep_Tool::Curve(theEdge, aFirst, aLast);
  if (aCurve.IsNull())
  {
    return false;
  }
  const BRepAdaptor_Curve anOther(theOther);
  const double            aFrom = anOther.FirstParameter();
  const double            aStep = (anOther.LastParameter() - aFrom) / 4.0;
  for (int i = 0; i <= 4; ++i)
  {
    GeomAPI_ProjectPointOnCurve aProj(anOther.Value(aFrom + aStep * i), aCurve, aFirst, aLast);
    if (aProj.NbPoints() == 0 || aProj.LowerDistance() > theTol)
    {
      return false;
    }
  }
  return true;
}

//=================================================================================================

//! THE LENSES OF THE BLENDS TAKEN OUT: a face of theResult on no face of theBody, its one wire two
//! edges between the same two vertices that run along each other within their tolerances and its
//! area no more than that width along them, is no face but the strip of a face a blend ate whole:
//! a blend ending on an arc of an earlier rounding of its own radius leaves it between that arc and
//! its own end (a step of two blocks of 10, the lower corner rounded R2 and the upper R2 on top of
//! it: a plane strip of 8.9e-16 mm^2 between the arc and its B-spline twin, refused as a face eaten
//! where the radius is one, given as a face where it varies). The strip is taken out, and both its
//! neighbours take one edge in place of the two: the edge of theBody where one of them is, copied
//! with its curve on the other neighbour laid, the copy keeping theBody as it was. theReShape keeps
//! what each became; returns whether a strip was taken out.
static bool ChFi3d_TakeOutLenses(const TopoDS_Shape&                   theBody,
                                 const TopoDS_Shape&                   theResult,
                                 const occ::handle<BRepTools_ReShape>& theReShape)
{
  const double                                           aLeast = Precision::Confusion();
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> anOwnFaces;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> anOwnEdges;
  for (TopExp_Explorer anEx(theBody, TopAbs_FACE); anEx.More(); anEx.Next())
  {
    anOwnFaces.Add(anEx.Current());
  }
  for (TopExp_Explorer anEx(theBody, TopAbs_EDGE); anEx.More(); anEx.Next())
  {
    anOwnEdges.Add(anEx.Current());
  }
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEdgeFaces;
  TopExp::MapShapesAndUniqueAncestors(theResult, TopAbs_EDGE, TopAbs_FACE, anEdgeFaces);
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aTaken;
  bool                                                   anyOut = false;
  for (TopExp_Explorer anEx(theResult, TopAbs_FACE); anEx.More(); anEx.Next())
  {
    const TopoDS_Face& aStrip = TopoDS::Face(anEx.Current());
    if (anOwnFaces.Contains(aStrip) || aTaken.Contains(aStrip))
    {
      continue;
    }
    std::vector<TopoDS_Edge> aSides;
    int                      aWires = 0;
    for (TopoDS_Iterator aWire(aStrip); aWire.More(); aWire.Next(), ++aWires)
    {
      for (TopoDS_Iterator anEdge(aWire.Value()); anEdge.More(); anEdge.Next())
      {
        aSides.push_back(TopoDS::Edge(anEdge.Value()));
      }
    }
    if (aWires != 1 || aSides.size() != 2 || BRep_Tool::Degenerated(aSides[0])
        || BRep_Tool::Degenerated(aSides[1]))
    {
      continue;
    }
    TopoDS_Vertex aV1, aV2, aW1, aW2;
    TopExp::Vertices(TopoDS::Edge(aSides[0].Oriented(TopAbs_FORWARD)), aV1, aV2);
    TopExp::Vertices(TopoDS::Edge(aSides[1].Oriented(TopAbs_FORWARD)), aW1, aW2);
    const bool isSameWay = aV1.IsSame(aW1) && aV2.IsSame(aW2);
    if (!isSameWay && !(aV1.IsSame(aW2) && aV2.IsSame(aW1)))
    {
      continue;
    }
    const double aTol =
      std::max({BRep_Tool::Tolerance(aSides[0]), BRep_Tool::Tolerance(aSides[1]), aLeast});
    // a strip no wider than the tolerance of its sides: its area, whichever way its wire runs, no
    // more than that width along its side (the strip of a step rounded R2 over R2 measured
    // 5.9e-9 mm^2 along 3.14 mm on its B-spline, -4.8e-8 laid on its plane)
    GProp_GProps anArea;
    BRepGProp::SurfaceProperties(aStrip, anArea);
    if (std::abs(anArea.Mass()) > aTol * GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(aSides[0])))
    {
      continue;
    }
    if (!ChFi3d_RunsAlong(aSides[1], aSides[0], aTol))
    {
      continue;
    }
    const bool         isFirstKept = anOwnEdges.Contains(aSides[0]) || !anOwnEdges.Contains(aSides[1]);
    const TopoDS_Edge& aKept       = isFirstKept ? aSides[0] : aSides[1];
    const TopoDS_Edge& aGone       = isFirstKept ? aSides[1] : aSides[0];
    const NCollection_List<TopoDS_Shape>* aGoneFaces = anEdgeFaces.Seek(aGone);
    const NCollection_List<TopoDS_Shape>* aKeptFaces = anEdgeFaces.Seek(aKept);
    if (aGoneFaces == nullptr || aKeptFaces == nullptr || aGoneFaces->Extent() != 2
        || aKeptFaces->Extent() != 2 || aTaken.Contains(aKept) || aTaken.Contains(aGone))
    {
      continue;
    }
    TopoDS_Face aBeyond;
    for (NCollection_List<TopoDS_Shape>::Iterator aF(*aGoneFaces); aF.More(); aF.Next())
    {
      if (!aF.Value().IsSame(aStrip))
      {
        aBeyond = TopoDS::Face(aF.Value());
      }
    }
    // a strip whose two sides bound one face beyond is a slit of that face, not a strip between two
    if (aBeyond.IsNull() || aTaken.Contains(aBeyond))
    {
      continue;
    }
    bool isSlit = false;
    for (NCollection_List<TopoDS_Shape>::Iterator aF(*aKeptFaces); aF.More(); aF.Next())
    {
      isSlit = isSlit || aF.Value().IsSame(aBeyond);
    }
    TopLoc_Location                 aLoc;
    const occ::handle<Geom_Surface> aSurface = BRep_Tool::Surface(aBeyond, aLoc);
    double                          aFirst = 0.0, aLast = 0.0;
    const occ::handle<Geom_Curve>   aCurve = BRep_Tool::Curve(aKept, aFirst, aLast);
    if (isSlit || aSurface.IsNull() || aCurve.IsNull())
    {
      continue;
    }
    const occ::handle<Geom_Surface> aPlaced =
      aLoc.IsIdentity() ? aSurface
                        : occ::down_cast<Geom_Surface>(aSurface->Transformed(aLoc.Transformation()));
    double                          aReached = aTol;
    const occ::handle<Geom2d_Curve> aLaid =
      GeomProjLib::Curve2d(aCurve, aFirst, aLast, aPlaced, aReached);
    if (aLaid.IsNull() || aReached > 10.0 * aTol)
    {
      continue;
    }
    // the copy keeps the curves of the edge kept and takes its curve on the face beyond
    const TopoDS_Edge aForward = TopoDS::Edge(aKept.Oriented(TopAbs_FORWARD));
    TopoDS_Edge       aCopy    = TopoDS::Edge(aForward.EmptyCopied());
    BRep_Builder      aBuilder;
    // the vertices as the edge holds them, without its location: the copy carries that location
    // itself, and they would be placed by it twice on a body placed by a location
    for (TopoDS_Iterator aV(aForward, true, false); aV.More(); aV.Next())
    {
      aBuilder.Add(aCopy, aV.Value());
    }
    aBuilder.UpdateEdge(aCopy, aLaid, aBeyond, std::max(aTol, aReached));
    theReShape->Replace(aForward, aCopy);
    theReShape->Replace(aGone.Oriented(TopAbs_FORWARD),
                        isSameWay ? aCopy : TopoDS::Edge(aCopy.Reversed()));
    theReShape->Remove(aStrip);
    aTaken.Add(aStrip);
    aTaken.Add(aKept);
    aTaken.Add(aGone);
    aTaken.Add(aBeyond);
    anyOut = true;
  }
  return anyOut;
}

//=================================================================================================

//! whether theResult of a blend of the open theInput (a sheet, an open shell) is sound where theInput
//! is: such a result is held by no closure, and is checked whole instead. Reported behaviour: the
//! halves of a disc sewn and rounded R75, one shifted by 5e-5 .. 3.5e-4, came out done with faces the
//! check refuses, at 7 of 41 shifts. A closed input, or an open one the check refuses itself, is not
//! asked.
static bool ChFi3d_OpenResultSound(const TopoDS_Shape& theInput, const TopoDS_Shape& theResult)
{
  if (ChFi3d_FreeEdges(theInput) == 0 || !BRepCheck_Analyzer(theInput).IsValid())
  {
    return true;
  }
  return BRepCheck_Analyzer(theResult).IsValid();
}

//=================================================================================================

//! Every contour of theStripes refused with theMessage and theStatus, and put among theBad: the
//! contours are the stripes up to the first with no spine, as they are counted (NbElements).
static void ChFi3d_NameEveryContour(const NCollection_List<occ::handle<ChFiDS_Stripe>>& theStripes,
                                    const char*                                         theMessage,
                                    const ChFiDS_ErrorStatus                            theStatus,
                                    NCollection_List<occ::handle<ChFiDS_Stripe>>&       theBad)
{
  for (NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator anIt(theStripes);
       anIt.More() && !anIt.Value()->Spine().IsNull();
       anIt.Next())
  {
    anIt.Value()->Spine()->SetErrorMessage(theMessage);
    anIt.Value()->Spine()->SetErrorStatus(theStatus);
    theBad.Append(anIt.Value());
  }
}

//=================================================================================================

//=================================================================================================
// PAIRS OF STRIPES THAT CAN MEET: ChFi3d_StripeEdgeInter acts only on a face both stripes stand on
// (an index > 0 shared by a SurfData of each), and there only on the lines of contact of the two
// (their crossing, their coincidence, a point where both end) and on the spine edges of the other
// (a line of contact running along an edge the other rounds). A pair with no shared face, or whose
// footprints on every shared face are apart, is passed over by it whole: a common vertex alone
// makes the pair neighbours, whose crossing is again looked for on a shared face only. The
// footprint of a stripe on a face is the box of its lines of contact there, of the pcurves of its
// spine edges on the face and of the vertices of those edges on it, widened by the reach of the
// checks (tol2d and the tolerance ChFi3d_ContactRunsAlong reads off the face). The pairs are found
// by a sweep along U on each face; for every stripe its partners further in the list, in the order
// of the list. Every top edge of a plate of 8 x 8 pockets rounded: 260 pairs looked at where all of
// them were 33 670, the result byte for byte the same.

struct ChFi3d_Footprint
{
  int       Face;
  int       Stripe;
  Bnd_Box2d Box;
};

static std::vector<std::vector<int>> ChFi3d_PairsThatCanMeet(
  const NCollection_List<occ::handle<ChFiDS_Stripe>>& theStripes,
  const TopOpeBRepDS_DataStructure&                   theDS,
  const double                                        theTol2d)
{
  std::vector<ChFi3d_Footprint>    aPrints;
  std::vector<std::vector<int>>    aPartners(theStripes.Extent());
  NCollection_DataMap<int, double> aGapOf;
  const auto                       aGap = [&](const int theFace) {
    if (const double* aKnown = aGapOf.Seek(theFace))
    {
      return *aKnown;
    }
    const TopoDS_Face         aFace = TopoDS::Face(theDS.Shape(theFace));
    const BRepAdaptor_Surface aSurf(aFace, false);
    const double aReach = 10.0 * std::max(theTol2d, BRep_Tool::Tolerance(aFace)) * 10.0;
    const double aWide =
      2.0 * std::max({10.0 * theTol2d, aSurf.UResolution(aReach), aSurf.VResolution(aReach)});
    aGapOf.Bind(theFace, aWide);
    return aWide;
  };
  int aStripe = 0;
  for (NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator anIt(theStripes); anIt.More();
       anIt.Next(), ++aStripe)
  {
    const occ::handle<ChFiDS_Stripe>& aSt  = anIt.Value();
    const auto&                       aSeq = aSt->SetOfSurfData();
    if (aSeq.IsNull())
    {
      continue;
    }
    NCollection_DataMap<int, Bnd_Box2d> aBoxOf;
    for (int i = 1; i <= aSeq->Length(); ++i)
    {
      const occ::handle<ChFiDS_SurfData>& aSD = aSeq->Value(i);
      for (const int aS : {1, 2})
      {
        const int aFace = aSD->Index(aS);
        if (aFace <= 0)
        {
          continue;
        }
        const ChFiDS_FaceInterference& aFI = aSD->Interference(aS);
        if (aFI.PCurveOnFace().IsNull())
        {
          continue;
        }
        if (!aBoxOf.IsBound(aFace))
        {
          aBoxOf.Bind(aFace, Bnd_Box2d());
        }
        Bnd_Box2d& aBox = aBoxOf.ChangeFind(aFace);
        BndLib_Add2dCurve::Add(aFI.PCurveOnFace(),
                               aFI.FirstParameter(),
                               aFI.LastParameter(),
                               0.0,
                               aBox);
      }
    }
    // the spine edges on each face of a footprint, and their vertices there
    const occ::handle<ChFiDS_Spine>& aSpine = aSt->Spine();
    for (NCollection_DataMap<int, Bnd_Box2d>::Iterator aB(aBoxOf); aB.More(); aB.Next())
    {
      Bnd_Box2d&        aBox  = aB.ChangeValue();
      const TopoDS_Face aFace = TopoDS::Face(theDS.Shape(aB.Key()));
      for (int e = 1; !aSpine.IsNull() && e <= aSpine->NbEdges(); ++e)
      {
        const TopoDS_Edge&              anEdge = aSpine->Edges(e);
        double                          aF = 0.0, aL = 0.0;
        const occ::handle<Geom2d_Curve> aPC = BRep_Tool::CurveOnSurface(anEdge, aFace, aF, aL);
        if (!aPC.IsNull())
        {
          BndLib_Add2dCurve::Add(aPC, aF, aL, 0.0, aBox);
          continue;
        }
        for (TopExp_Explorer aV(anEdge, TopAbs_VERTEX); aV.More(); aV.Next())
        {
          for (TopExp_Explorer aFV(aFace, TopAbs_VERTEX); aFV.More(); aFV.Next())
          {
            if (aFV.Current().IsSame(aV.Current()))
            {
              aBox.Add(BRep_Tool::Parameters(TopoDS::Vertex(aV.Current()), aFace));
              break;
            }
          }
        }
      }
      aBox.Enlarge(aGap(aB.Key()));
      aPrints.push_back({aB.Key(), aStripe, aBox});
    }
  }
  std::sort(aPrints.begin(),
            aPrints.end(),
            [](const ChFi3d_Footprint& theA, const ChFi3d_Footprint& theB) {
              if (theA.Face != theB.Face)
              {
                return theA.Face < theB.Face;
              }
              double aXa = 0.0, aYa = 0.0, aXb = 0.0, aYb = 0.0, aU = 0.0, aV = 0.0;
              theA.Box.Get(aXa, aYa, aU, aV);
              theB.Box.Get(aXb, aYb, aU, aV);
              return aXa < aXb;
            });
  for (size_t i = 0; i < aPrints.size(); ++i)
  {
    double aX1 = 0.0, aY1 = 0.0, aX2 = 0.0, aY2 = 0.0;
    aPrints[i].Box.Get(aX1, aY1, aX2, aY2);
    for (size_t j = i + 1; j < aPrints.size() && aPrints[j].Face == aPrints[i].Face; ++j)
    {
      double aXj = 0.0, aYj = 0.0, aU = 0.0, aV = 0.0;
      aPrints[j].Box.Get(aXj, aYj, aU, aV);
      if (aXj > aX2)
      {
        break;
      }
      if (aPrints[i].Stripe != aPrints[j].Stripe && !aPrints[i].Box.IsOut(aPrints[j].Box))
      {
        const int aLo = std::min(aPrints[i].Stripe, aPrints[j].Stripe);
        aPartners[aLo].push_back(std::max(aPrints[i].Stripe, aPrints[j].Stripe));
      }
    }
  }
  for (std::vector<int>& aList : aPartners)
  {
    std::sort(aList.begin(), aList.end());
    aList.erase(std::unique(aList.begin(), aList.end()), aList.end());
  }
  return aPartners;
}

//=================================================================================================

//! THE FLAT FACES OF THE BLENDS LAID ON THEIR PLANES: a face of theResult on no surface of theBody
//! whose surface is a B-spline lying in a plane within Precision::Confusion() is made again on that
//! plane with the same edges, its normal the way the face looked, the curves of its edges on the
//! plane laid; theReShape keeps what each became. The cap across a stopped end whose side runs
//! along a cylinder is filled as such a B-spline: laid so, it is a plane face, as a cut across the
//! spine is, and its area that of the section (0.253846091 of a rounding R1, the B-spline
//! 0.254788723).
static bool ChFi3d_FlatOnPlanes(const TopoDS_Shape&                   theBody,
                                const TopoDS_Shape&                   theResult,
                                const occ::handle<BRepTools_ReShape>& theReShape)
{
  // the surfaces of the body as their faces hold them, not copies placed by a location
  NCollection_Map<occ::handle<Standard_Transient>> anOwn;
  for (TopExp_Explorer anEx(theBody, TopAbs_FACE); anEx.More(); anEx.Next())
  {
    TopLoc_Location aLoc;
    anOwn.Add(BRep_Tool::Surface(TopoDS::Face(anEx.Current()), aLoc));
  }
  bool                                                   anyLaid = false;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeen;
  for (TopExp_Explorer anEx(theResult, TopAbs_FACE); anEx.More(); anEx.Next())
  {
    const TopoDS_Face aFace = TopoDS::Face(anEx.Current());
    // a face placed by a location of its own is left as it is: its wires carry that location; a
    // strip taken out as a lens is not laid again (ChFi3d_TakeOutLenses)
    if (!aSeen.Add(aFace) || !aFace.Location().IsIdentity() || theReShape->IsRecorded(aFace))
    {
      continue;
    }
    TopLoc_Location                 aLoc;
    const occ::handle<Geom_Surface> aSurface = BRep_Tool::Surface(aFace, aLoc);
    if (aSurface.IsNull() || anOwn.Contains(aSurface)
        || !aSurface->IsKind(STANDARD_TYPE(Geom_BSplineSurface)))
    {
      continue;
    }
    GeomLib_IsPlanarSurface aPlanar(aSurface, Precision::Confusion());
    if (!aPlanar.IsPlanar())
    {
      continue;
    }
    // the plane the way the surface's own normal looks at its middle
    double aU1, aU2, aV1, aV2;
    aSurface->Bounds(aU1, aU2, aV1, aV2);
    gp_Pnt aMid;
    gp_Vec aDU, aDV;
    aSurface->D1(0.5 * (aU1 + aU2), 0.5 * (aV1 + aV2), aMid, aDU, aDV);
    const gp_Vec aNormal = aDU.Crossed(aDV);
    if (aNormal.Magnitude() < gp::Resolution())
    {
      continue;
    }
    gp_Pln aPlane = aPlanar.Plan();
    if (gp_Vec(aPlane.Axis().Direction()).Dot(aNormal) < 0.0)
    {
      aPlane.SetAxis(aPlane.Axis().Reversed());
    }
    const gp_Ax3 aFrame = aPlane.Position();
    if (!aFrame.Direct())
    {
      continue;
    }
    TopoDS_Face  aNew;
    BRep_Builder aBuilder;
    aBuilder.MakeFace(aNew, new Geom_Plane(aPlane), aLoc, BRep_Tool::Tolerance(aFace));
    // a degenerated edge - a ruled cap drawn to the vertex - is no edge on a plane: its two
    // neighbours meet at that vertex
    NCollection_List<TopoDS_Shape> anEdges;
    for (TopoDS_Iterator aWire(aFace.Oriented(TopAbs_FORWARD)); aWire.More(); aWire.Next())
    {
      TopoDS_Wire aLaid;
      aBuilder.MakeWire(aLaid);
      for (TopoDS_Iterator anEdge(aWire.Value()); anEdge.More(); anEdge.Next())
      {
        if (BRep_Tool::Degenerated(TopoDS::Edge(anEdge.Value())))
        {
          continue;
        }
        aBuilder.Add(aLaid, anEdge.Value());
        anEdges.Append(anEdge.Value());
      }
      // the edges took the wire's orientation as they were read: the loop laid runs the way the
      // face's did
      aLaid.Closed(true);
      aBuilder.Add(aNew, aLaid);
    }
    BRepLib::BuildPCurveForEdgesOnPlane(anEdges, aNew);
    theReShape->Replace(aFace.Oriented(TopAbs_FORWARD), aNew);
    anyLaid = true;
  }
  return anyLaid;
}

//=================================================================================================

void ChFi3d_Builder::Compute()
{
  myRunOutSides.Clear();
  myRunOutCuts.Clear();
  Compute(Message_ProgressRange());
}

//=================================================================================================

ChFi3d_WorkDone ChFi3d_Builder::WorkDone() const
{
  ChFi3d_WorkDone aDone = myWork;
  aDone.FacesRead += myFaceTools.Made();
  return aDone;
}

//=================================================================================================

bool ChFi3d_Builder::IsStopped() const
{
  return myStopped;
}

//=================================================================================================

void ChFi3d_Builder::Compute(const Message_ProgressRange& theRange)
{
  myWork.FacesRead += myFaceTools.Made();
  myFaceTools.Clear();
  // four shares of the work: the stripes, the corners, the pairs of stripes, the result built
  Message_ProgressScope aWork(theRange, "Fillet", 4);
  myStopped        = false;
  const auto aStop = [this]() {
    myStopped = true;
    done      = false;
    hasresult = false;
  };

  // the scope a walk hears the stop of lives in this call: cleared on every way out of it, an
  // exception too, so no later walk (a simulation after a build not done) asks a scope gone
  struct BreakCleared
  {
    Message_ProgressScope*& myBreakOf;

    ~BreakCleared() { myBreakOf = nullptr; }
  } aBreakCleared{myBreak};

#ifdef OCCT_DEBUG // perf
  t_total              = 0;
  t_extent             = 0;
  t_perfsetofsurf      = 0;
  t_perffilletonvertex = 0;
  t_filds              = 0;
  t_reconstruction     = 0;
  t_setregul           = 0;
  t_perfsetofkpart     = 0;
  t_perfsetofkgen      = 0;
  t_makextremities     = 0;
  t_performsurf        = 0;
  t_startsol           = 0;
  t_perform1corner     = 0;
  t_perform2corner     = 0;
  t_perform3corner     = 0;
  t_performmore3corner = 0;
  t_inter              = 0;
  t_same               = 0;
  t_sameinter          = 0;
  t_plate              = 0;
  t_approxplate        = 0;
  t_batten             = 0;
  t_remplissage        = 0;
  t_t3cornerinit       = 0;
  t_spherique          = 0;
  t_torique            = 0;
  t_notfilling         = 0;
  t_filling            = 0;
  t_performatend       = 0;
  t_t2cornerinit       = 0;
  t_perf2cornerbyinter = 0;
  t_chfikpartcompdata  = 0;
  t_cheminement        = 0;
  t_sameparam          = 0;
  t_computedata        = 0;
  t_completedata       = 0;
  t_t2cornerDS         = 0;
  t_t3cornerDS         = 0;
  ChFi3d_InitChron(cl_total);
  ChFi3d_InitChron(cl_extent);
#endif
  UpdateTolesp();

  if (myListStripe.IsEmpty())
  {
    throw Standard_Failure("There are no suitable edges for chamfer or fillet");
  }

  Reset();
  myDS                             = new TopOpeBRepDS_HDataStructure();
  TopOpeBRepDS_DataStructure& DStr = myDS->ChangeDS();
  done                             = true;
  hasresult                        = false;

  // filling of myVDatatMap
  NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator itel;

  for (itel.Initialize(myListStripe); itel.More(); itel.Next())
  {
    if ((itel.Value()->Spine()->FirstStatus() <= ChFiDS_BreakPoint))
    {
      myVDataMap.Add(itel.Value()->Spine()->FirstVertex(), itel.Value());
    }
    else if (itel.Value()->Spine()->FirstStatus() == ChFiDS_FreeBoundary)
    {
      ExtentOneCorner(itel.Value()->Spine()->FirstVertex(), itel.Value());
    }
    if ((itel.Value()->Spine()->LastStatus() <= ChFiDS_BreakPoint))
    {
      myVDataMap.Add(itel.Value()->Spine()->LastVertex(), itel.Value());
    }
    else if (itel.Value()->Spine()->LastStatus() == ChFiDS_FreeBoundary)
    {
      ExtentOneCorner(itel.Value()->Spine()->LastVertex(), itel.Value());
    }
  }
  // preanalysis to evaluate the extensions.
  ExtentAnalyse();

#ifdef OCCT_DEBUG // perf
  ChFi3d_ResultChron(cl_extent, t_extent);
  ChFi3d_InitChron(cl_perfsetofsurf);
#endif

  // Construction of the stripe of fillet on each stripe.
  Message_ProgressScope aStripes(aWork.Next(), "Stripes", std::max(1, myListStripe.Extent()));
  // a walk of a stripe hears the stop at its every step: a long stripe is let go at once, not once
  // it ends
  myBreak = &aStripes;
  for (itel.Initialize(myListStripe); itel.More(); itel.Next(), aStripes.Next())
  {
    if (!aStripes.More())
    {
      myBreak = nullptr;
      aStop();
      return;
    }
    itel.Value()->Spine()->SetErrorStatus(ChFiDS_Ok);
    try
    {
      OCC_CATCH_SIGNALS
      PerformSetOfSurf(itel.ChangeValue());
    }
    catch (Standard_Failure const& anException)
    {
      if (myStopped || !aStripes.More())
      {
        myBreak = nullptr;
        aStop();
        return;
      }
#ifdef OCCT_DEBUG
      std::cout << "EXCEPTION Stripe compute " << anException << std::endl;
#endif
      if (!itel.Value()->Spine().IsNull())
      {
        itel.Value()->Spine()->SetErrorMessage(anException.what());
      }
      badstripes.Append(itel.Value());
      done = true;
      if (!itel.Value()->Spine().IsNull() && itel.Value()->Spine()->ErrorStatus() == ChFiDS_Ok)
      {
        itel.Value()->Spine()->SetErrorStatus(ChFiDS_Error);
      }
    }
    if (!done)
    {
      // a stripe that failed without an exception still names its contour, by a status of its own
      if (!itel.Value()->Spine().IsNull() && itel.Value()->Spine()->ErrorStatus() == ChFiDS_Ok)
      {
        itel.Value()->Spine()->SetErrorStatus(ChFiDS_Error);
      }
      badstripes.Append(itel.Value());
    }
    done = true;
  }
  done = (badstripes.IsEmpty());
  // the roundings of two edges of one face whose contacts cross over it meet in their ridge
  std::vector<ChFi3d_RidgeEnd> aRidgeEnds;
  if (done)
  {
    myWork.StripePairs += ChFi3d_LayRidges(myListStripe, DStr, tolesp, aRidgeEnds, myRidgePairs);
  }
  if (done)
  {
    try
    {
      OCC_CATCH_SIGNALS
      CutAtSeamOnTangentEnd();
    }
    catch (Standard_Failure const&)
    {
      // the stripes stay as they were laid
    }
  }

#ifdef OCCT_DEBUG // perf
  ChFi3d_ResultChron(cl_perfsetofsurf, t_perfsetofsurf);
  ChFi3d_InitChron(cl_perffilletonvertex);
#endif

  // construct fillets on each vertex + feed the Ds
  Message_ProgressScope aCorners(aWork.Next(), "Corners", std::max(1, myVDataMap.Extent()));
  myBreak = &aCorners;
  if (done)
  {
    int j;
    for (j = 1; j <= myVDataMap.Extent(); j++, aCorners.Next())
    {
      if (!aCorners.More())
      {
        myBreak = nullptr;
        aStop();
        return;
      }
      try
      {
        OCC_CATCH_SIGNALS
        PerformFilletOnVertex(j);
      }
      catch (Standard_Failure const& anException)
      {
        if (myStopped || !aCorners.More())
        {
          myBreak = nullptr;
          aStop();
          return;
        }
#ifdef OCCT_DEBUG
        std::cout << "EXCEPTION Corner compute " << anException << std::endl;
#endif
        badvertices.Append(myVDataMap.FindKey(j));
        badvertexmessages.Append(TCollection_AsciiString(anException.what()));
        hasresult = false;
        done      = true;
      }
      if (!done)
      {
        badvertices.Append(myVDataMap.FindKey(j));
        badvertexmessages.Append(TCollection_AsciiString());
      }
      done = true;
    }
    if (!hasresult)
    {
      done = badvertices.IsEmpty();
    }
  }

#ifdef OCCT_DEBUG // perf
  ChFi3d_ResultChron(cl_perffilletonvertex, t_perffilletonvertex);
  ChFi3d_InitChron(cl_filds);
#endif

  NCollection_Map<int> MapIndSo;
  TopExp_Explorer      expso(myShape, TopAbs_SOLID);
  for (; expso.More(); expso.Next())
  {
    const TopoDS_Shape& cursol    = expso.Current();
    int                 indcursol = DStr.AddShape(cursol);
    MapIndSo.Add(indcursol);
  }
  TopExp_Explorer expsh(myShape, TopAbs_SHELL, TopAbs_SOLID);
  for (; expsh.More(); expsh.Next())
  {
    const TopoDS_Shape& cursh    = expsh.Current();
    int                 indcursh = DStr.AddShape(cursh);
    MapIndSo.Add(indcursh);
  }
  if (done)
  {
    int i1;
    std::vector<std::vector<int>>           aPartnersOf;
    std::vector<occ::handle<ChFiDS_Stripe>> aStripeAt;
    myBreak = nullptr;
    Message_ProgressScope aPairs(aWork.Next(), "Pairs", std::max(1, myListStripe.Extent()));
    for (itel.Initialize(myListStripe), i1 = 0; itel.More(); itel.Next(), i1++, aPairs.Next())
    {
      if (!aPairs.More())
      {
        aStop();
        return;
      }
      const occ::handle<ChFiDS_Stripe>& st = itel.Value();
      // 05/02/02 akm vvv : (OCC119) First we'll check ain't there
      //                    intersections between fillets
      if (i1 == 0)
      {
        aPartnersOf = ChFi3d_PairsThatCanMeet(myListStripe, DStr, tol2d);
        aStripeAt.clear();
        for (NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator anAll(myListStripe);
             anAll.More();
             anAll.Next())
        {
          aStripeAt.push_back(anAll.Value());
        }
      }
      for (const int i2 : aPartnersOf[i1])
      {
        ++myWork.StripePairs;
        occ::handle<ChFiDS_Stripe> aCheckStripe = aStripeAt[i2];
        try
        {
          OCC_CATCH_SIGNALS
          ChFi3d_StripeEdgeInter(st, aCheckStripe, DStr, tol2d, tolesp);
        }
        catch (Standard_Failure const& anException)
        {
#ifdef OCCT_DEBUG
          std::cout << "EXCEPTION Fillets compute " << anException << std::endl;
#endif
          // The stripes met here may carry no spine any more: the words are kept only beside a live
          // one. Both of the pair are named, each with the status of crossing: the one walked first
          // is not the one to blame more than the other (measured: of two roundings R6 and R1
          // crossing, the one walked first is the edge of R1). a face eaten to a point by the two
          // is no crossing of theirs
          const ChFiDS_ErrorStatus aStatus =
            std::strcmp(anException.what(), THE_FACE_EATEN_TO_A_POINT) == 0 ? ChFiDS_FaceEaten
                                                                            : ChFiDS_StripesCross;
          for (const occ::handle<ChFiDS_Stripe>& crossed : {st, aCheckStripe})
          {
            if (!crossed->Spine().IsNull())
            {
              crossed->Spine()->SetErrorMessage(anException.what());
              crossed->Spine()->SetErrorStatus(aStatus);
            }
            bool listed = false;
            for (NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator bad(badstripes); bad.More(); bad.Next())
            {
              listed = listed || bad.Value() == crossed;
            }
            if (!listed)
            {
              badstripes.Append(crossed);
            }
          }
          hasresult = false;
          done      = false;
          break;
        }
      }
      // 05/02/02 akm ^^^
      int solidindex = st->SolidIndex();
      try
      {
        OCC_CATCH_SIGNALS
        ChFi3d_FilDS(solidindex, st, DStr, myRegul, tolapp3d, tol2d);
      }
      catch (Standard_Failure const& anException)
      {
        // a stripe the data structure cannot take (the end of a lip cut where it cannot be laid) is
        // a faulty contour named in its words, not an open shell
        if (!st->Spine().IsNull())
        {
          st->Spine()->SetErrorMessage(anException.what());
          st->Spine()->SetErrorStatus(ChFiDS_Error);
        }
        badstripes.Append(st);
        hasresult = false;
        done      = false;
      }
      if (!done)
      {
        break;
      }
    }

#ifdef OCCT_DEBUG // perf
    ChFi3d_ResultChron(cl_filds, t_filds);
    ChFi3d_InitChron(cl_reconstruction);
#endif

    if (done)
    {
      BRep_Builder B1;
      ChFi3d_TightenRidges(DStr, aRidgeEnds);
      CompleteDS(DStr, myShape);
      // Update tolerances on vertex to max adjacent edges or
      // Update tolerances on degenerated edge to max of adjacent vertexes.
      TopOpeBRepDS_CurveExplorer cex(DStr);
      for (; cex.More(); cex.Next())
      {
        TopOpeBRepDS_Curve& c     = *((TopOpeBRepDS_Curve*)(void*)&(cex.Curve()));
        double              tolc  = 0.;
        bool                degen = c.Curve().IsNull();
        if (!degen)
        {
          tolc = c.Tolerance();
        }
        int                        ic = cex.Index();
        TopOpeBRepDS_PointIterator It(myDS->CurvePoints(ic));
        for (; It.More(); It.Next())
        {
          occ::handle<TopOpeBRepDS_CurvePointInterference> II;
          II = occ::down_cast<TopOpeBRepDS_CurvePointInterference>(It.Value());
          if (II.IsNull())
          {
            continue;
          }
          TopOpeBRepDS_Kind gk = II->GeometryType();
          int               gi = II->Geometry();
          if (gk == TopOpeBRepDS_VERTEX)
          {
            const TopoDS_Vertex& v    = TopoDS::Vertex(myDS->Shape(gi));
            double               tolv = BRep_Tool::Tolerance(v);
            if (tolv > 0.0001)
            {
              tolv += 0.0003;
              if (tolc < tolv)
              {
                tolc = tolv + 0.00001;
              }
            }
            if (degen && tolc < tolv)
            {
              tolc = tolv;
            }
            else if (tolc > tolv)
            {
              B1.UpdateVertex(v, tolc);
            }
          }
          else if (gk == TopOpeBRepDS_POINT)
          {
            TopOpeBRepDS_Point& p    = DStr.ChangePoint(gi);
            double              tolp = p.Tolerance();
            if (degen && tolc < tolp)
            {
              tolc = tolp;
            }
            else if (tolc > tolp)
            {
              p.Tolerance(tolc);
            }
          }
        }
        if (degen)
        {
          c.Tolerance(tolc);
        }
      }
      if (!aWork.More())
      {
        aStop();
        return;
      }
      myCoup->Perform(myDS);
      NCollection_Map<int>::Iterator It(MapIndSo);
      for (; It.More(); It.Next())
      {
        int                 indsol   = It.Key();
        const TopoDS_Shape& curshape = DStr.Shape(indsol);
        myCoup->MergeSolid(curshape, TopAbs_IN);
      }

      int i = 1, n = DStr.NbShapes();
      for (; i <= n; i++)
      {
        const TopoDS_Shape S = DStr.Shape(i);
        if (S.ShapeType() != TopAbs_EDGE)
        {
          continue;
        }
        bool issplitIN = myCoup->IsSplit(S, TopAbs_IN);
        if (!issplitIN)
        {
          continue;
        }
        NCollection_List<TopoDS_Shape>::Iterator it(myCoup->Splits(S, TopAbs_IN));
        for (; it.More(); it.Next())
        {
          const TopoDS_Edge& newE = TopoDS::Edge(it.Value());
          double             tole = BRep_Tool::Tolerance(newE);
          TopExp_Explorer    exv(newE, TopAbs_VERTEX);
          for (; exv.More(); exv.Next())
          {
            const TopoDS_Vertex& v    = TopoDS::Vertex(exv.Current());
            double               tolv = BRep_Tool::Tolerance(v);
            if (tole > tolv)
            {
              B1.UpdateVertex(v, tole);
            }
          }
        }
      }
      if (!hasresult)
      {
        B1.MakeCompound(TopoDS::Compound(myShapeResult));
        for (It = NCollection_Map<int>::Iterator(MapIndSo); It.More(); It.Next())
        {
          int                                      indsol   = It.Key();
          const TopoDS_Shape&                      curshape = DStr.Shape(indsol);
          NCollection_List<TopoDS_Shape>::Iterator its      = myCoup->Merged(curshape, TopAbs_IN);
          if (!its.More())
          {
            B1.Add(myShapeResult, curshape);
          }
          else
          {
            // If the old type of Shape is Shell, Shell is placed instead of Solid,
            // However there is a problem for compound of open Shell.
            while (its.More())
            {
              const TopAbs_ShapeEnum letype = curshape.ShapeType();
              if (letype == TopAbs_SHELL)
              {
                TopExp_Explorer     expsh2(its.Value(), TopAbs_SHELL);
                const TopoDS_Shape& cursh = expsh2.Current();
                B1.Add(myShapeResult, cursh);
                its.Next();
              }
              else
              {
                B1.Add(myShapeResult, its.Value());
                its.Next();
              }
            }
          }
        }
      }
      // the flat faces laid on their planes before the result is judged and its regularities coded:
      // both read the surfaces of its faces
      myFlat = new BRepTools_ReShape();
      if (!hasresult)
      {
        // a strip whose sides cannot be measured or laid is left as it is, the strips recorded
        // before it taken out
        bool anyLensOut = true;
        try
        {
          OCC_CATCH_SIGNALS
          anyLensOut = ChFi3d_TakeOutLenses(myShape, myShapeResult, myFlat);
        }
        catch (Standard_Failure const&)
        {
          anyLensOut = true;
        }
        const bool anyLaid    = ChFi3d_FlatOnPlanes(myShape, myShapeResult, myFlat);
        if (anyLensOut || anyLaid)
        {
          myShapeResult = myFlat->Apply(myShapeResult);
        }
      }
      // a result merged from blends that meet across a face eaten whole is built, but may come out
      // with a plane face turned inside out, a loop of edges of no length or a hole in its shell:
      // such a result is refused, not given
      bool aHolds = true;
      bool aSound = true;
      if (!hasresult)
      {
        try
        {
          OCC_CATCH_SIGNALS
          aHolds = ChFi3d_ResultHolds(myShape, myShapeResult);
          // A RIDGE NEEDS ONE FACE CLOSING BOTH ROUNDINGS AT EACH END: where the face between them
          // runs on past their ends (two ribs shorter than the plate they stand on, a gap of 3
          // between them, their feet rounded R2) their caps are two faces that would have to become
          // one, and the merge leaves wires that do not close. Looked at by the whole check only
          // where contours meet in a ridge, and a body not sound before is not held to it
          if (aHolds && !myRidgePairs.empty() && !BRepCheck_Analyzer(myShapeResult).IsValid())
          {
            aHolds = !BRepCheck_Analyzer(myShape).IsValid();
          }
        }
        catch (Standard_Failure const&)
        {
          // a result whose faces or edges cannot be measured is no result to give
          aHolds = false;
        }
        try
        {
          OCC_CATCH_SIGNALS
          aSound = !aHolds || ChFi3d_OpenResultSound(myShape, myShapeResult);
        }
        catch (Standard_Failure const&)
        {
          // a sheet whose check cannot be finished is not taken for sound
          aSound = false;
        }
      }
      if (aHolds && !aSound)
      {
        // a sheet left not sound by its blends: which blend cannot be told from the sheet, every contour is
        // named, with words of their own
        ChFi3d_NameEveryContour(myListStripe,
                                "the blends leave the sheet they are laid on not sound",
                                ChFiDS_Error,
                                badstripes);
        hasresult = true;
      }
      if (!aHolds)
      {
        // which of the blends ate the face cannot be told from the body: every contour is named,
        // with the words; the contours are the stripes up to the first with no spine, as they are
        // counted (`NbElements`)
        ChFi3d_NameEveryContour(myListStripe,
                                "the blends meeting across a face they eat leave no sound body",
                                ChFiDS_FaceEaten,
                                badstripes);
        hasresult = true;
      }
      if (hasresult)
      {
        done = false;
        B1.MakeCompound(TopoDS::Compound(badShape));
        for (It = NCollection_Map<int>::Iterator(MapIndSo); It.More(); It.Next())
        {
          int                                      indsol   = It.Key();
          const TopoDS_Shape&                      curshape = DStr.Shape(indsol);
          NCollection_List<TopoDS_Shape>::Iterator its      = myCoup->Merged(curshape, TopAbs_IN);
          if (!its.More())
          {
            B1.Add(badShape, curshape);
          }
          else
          {
            while (its.More())
            {
              B1.Add(badShape, its.Value());
              its.Next();
            }
          }
        }
      }
#ifdef OCCT_DEBUG // perf
      ChFi3d_ResultChron(cl_reconstruction, t_reconstruction);
      ChFi3d_InitChron(cl_setregul);
#endif

      // Regularities are coded after cutting.
      SetRegul();

#ifdef OCCT_DEBUG // perf
      ChFi3d_ResultChron(cl_setregul, t_setregul);
#endif
    }
  }
#ifdef OCCT_DEBUG // perf
  ChFi3d_ResultChron(cl_total, t_total);
#endif

  // display of time for perfs

#ifdef OCCT_DEBUG
  if (ChFi3d_GettraceCHRON())
  {
    std::cout << std::endl;
    std::cout << "COMPUTE: temps total " << t_total << "s  dont :" << std::endl;
    std::cout << "- Init + ExtentAnalyse " << t_extent << "s" << std::endl;
    std::cout << "- PerformSetOfSurf " << t_perfsetofsurf << "s" << std::endl;
    std::cout << "- PerformFilletOnVertex " << t_perffilletonvertex << "s" << std::endl;
    std::cout << "- FilDS " << t_filds << "s" << std::endl;
    std::cout << "- Reconstruction " << t_reconstruction << "s" << std::endl;
    std::cout << "- SetRegul " << t_setregul << "s" << std::endl << std::endl;

    std::cout << std::endl;
    std::cout << "temps PERFORMSETOFSURF " << t_perfsetofsurf << "s  dont : " << std::endl;
    std::cout << "- SetofKPart " << t_perfsetofkpart << "s" << std::endl;
    std::cout << "- SetofKGen " << t_perfsetofkgen << "s" << std::endl;
    std::cout << "- MakeExtremities " << t_makextremities << "s" << std::endl << std::endl;

    std::cout << "temps SETOFKGEN " << t_perfsetofkgen << "s dont : " << std::endl;
    std::cout << "- PerformSurf " << t_performsurf << "s" << std::endl;
    std::cout << "- starsol " << t_startsol << "s" << std::endl << std::endl;

    std::cout << "temps PERFORMSURF " << t_performsurf << "s  dont : " << std::endl;
    std::cout << "- computedata " << t_computedata << "s" << std::endl;
    std::cout << "- completedata " << t_completedata << "s" << std::endl << std::endl;

    std::cout << "temps PERFORMFILLETVERTEX " << t_perffilletonvertex << "s dont : " << std::endl;
    std::cout << "- PerformOneCorner " << t_perform1corner << "s" << std::endl;
    std::cout << "- PerformIntersectionAtEnd " << t_performatend << "s" << std::endl;
    std::cout << "- PerformTwoCorner " << t_perform2corner << "s" << std::endl;
    std::cout << "- PerformThreeCorner " << t_perform3corner << "s" << std::endl;
    std::cout << "- PerformMoreThreeCorner " << t_performmore3corner << "s" << std::endl
              << std::endl;

    std::cout << "temps PerformOneCorner " << t_perform1corner << "s dont:" << std::endl;
    std::cout << "- temps condition if (same) " << t_same << "s " << std::endl;
    std::cout << "- temps condition if (inter) " << t_inter << "s " << std::endl;
    std::cout << "- temps condition if (same inter) " << t_sameinter << "s " << std::endl
              << std::endl;

    std::cout << "temps PerformTwocorner " << t_perform2corner << "s  dont:" << std::endl;
    std::cout << "- temps initialisation " << t_t2cornerinit << "s" << std::endl;
    std::cout << "- temps PerformTwoCornerbyInter " << t_perf2cornerbyinter << "s" << std::endl;
    std::cout << "- temps ChFiKPart_ComputeData " << t_chfikpartcompdata << "s" << std::endl;
    std::cout << "- temps cheminement " << t_cheminement << "s" << std::endl;
    std::cout << "- temps remplissage " << t_remplissage << "s" << std::endl;
    std::cout << "- temps mise a jour stripes  " << t_t2cornerDS << "s" << std::endl << std::endl;

    std::cout << " temps PerformThreecorner " << t_perform3corner << "s  dont:" << std::endl;
    std::cout << "- temps initialisation " << t_t3cornerinit << "s" << std::endl;
    std::cout << "- temps cas spherique  " << t_spherique << "s" << std::endl;
    std::cout << "- temps cas torique  " << t_torique << "s" << std::endl;
    std::cout << "- temps notfilling " << t_notfilling << "s" << std::endl;
    std::cout << "- temps filling " << t_filling << "s" << std::endl;
    std::cout << "- temps mise a jour stripes  " << t_t3cornerDS << "s" << std::endl << std::endl;

    std::cout << "temps PerformMore3Corner " << t_performmore3corner << "s dont:" << std::endl;
    std::cout << "-temps plate " << t_plate << "s " << std::endl;
    std::cout << "-temps approxplate " << t_approxplate << "s " << std::endl;
    std::cout << "-temps batten " << t_batten << "s " << std::endl << std::endl;

    std::cout << "TEMPS DIVERS " << std::endl;
    std::cout << "-temps ChFi3d_sameparameter " << t_sameparam << "s" << std::endl << std::endl;
  }
#endif
  //
  // Inspect the new faces to provide sameparameter
  // if it is necessary
  if (IsDone())
  {
    double                                   SameParTol = Precision::Confusion();
    int                                      aNbSurfaces, iF;
    NCollection_List<TopoDS_Shape>::Iterator aIt;
    //
    aNbSurfaces = myDS->NbSurfaces();

    for (iF = 1; iF <= aNbSurfaces; ++iF)
    {
      const NCollection_List<TopoDS_Shape>& aLF = myCoup->NewFaces(iF);
      aIt.Initialize(aLF);
      for (; aIt.More(); aIt.Next())
      {
        const TopoDS_Shape& aF = aIt.Value();
        BRepLib::SameParameter(aF, SameParTol, true);
        ShapeFix::SameParameter(aF, false, SameParTol);
      }
    }
  }
}

//=======================================================================
// function : PerformSingularCorner
// purpose  : Load vertex and degenerated edges.
//=======================================================================

void ChFi3d_Builder::PerformSingularCorner(const int Index)
{
  NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator It;
  occ::handle<ChFiDS_Stripe>                             stripe;
  TopOpeBRepDS_DataStructure&                            DStr = myDS->ChangeDS();
  const TopoDS_Vertex&                                   Vtx  = myVDataMap.FindKey(Index);

  occ::handle<ChFiDS_SurfData> Fd;
  int                          i, Icurv;
  int                          Ivtx = 0;
  for (It.Initialize(myVDataMap(Index)), i = 0; It.More(); It.Next(), i++)
  {
    stripe = It.Value();
    // SurfData concerned and its CommonPoints,
    int  sens                     = 0;
    int  num                      = ChFi3d_IndexOfSurfData(Vtx, stripe, sens);
    bool isfirst                  = (sens == 1);
    Fd                            = stripe->SetOfSurfData()->Sequence().Value(num);
    const ChFiDS_CommonPoint& CV1 = Fd->Vertex(isfirst, 1);
    const ChFiDS_CommonPoint& CV2 = Fd->Vertex(isfirst, 2);
    // Is it always degenerated ?
    if (CV1.Point().IsEqual(CV2.Point(), 0))
    {
      // if yes the vertex is stored in the stripe
      // and the edge at end is created
      if (i == 0)
      {
        Ivtx = ChFi3d_IndexPointInDS(CV1, DStr);
      }
      double                    tolreached;
      double                    Pardeb, Parfin;
      gp_Pnt2d                  VOnS1, VOnS2;
      occ::handle<Geom_Curve>   C3d;
      occ::handle<Geom2d_Curve> PCurv;
      TopOpeBRepDS_Curve        Crv;
      if (isfirst)
      {
        VOnS1 =
          Fd->InterferenceOnS1().PCurveOnSurf()->Value(Fd->InterferenceOnS1().FirstParameter());
        VOnS2 =
          Fd->InterferenceOnS2().PCurveOnSurf()->Value(Fd->InterferenceOnS2().FirstParameter());
      }
      else
      {
        VOnS1 =
          Fd->InterferenceOnS1().PCurveOnSurf()->Value(Fd->InterferenceOnS1().LastParameter());
        VOnS2 =
          Fd->InterferenceOnS2().PCurveOnSurf()->Value(Fd->InterferenceOnS2().LastParameter());
      }

      if (VOnS1.Distance(VOnS2) <= tolapp2d)
      {
        // the two sides meet at one point of the surface too: the blend closes at a vertex, no end
        // edge
        stripe->SetCurve(0, isfirst);
        stripe->SetIndexPoint(Ivtx, isfirst, 1);
        stripe->SetIndexPoint(Ivtx, isfirst, 2);
        continue;
      }
      ChFi3d_ComputeArete(CV1,
                          VOnS1,
                          CV2,
                          VOnS2,
                          DStr.Surface(Fd->Surf()).Surface(),
                          C3d,
                          PCurv,
                          Pardeb,
                          Parfin,
                          tolapp3d,
                          tolapp2d,
                          tolreached,
                          0);
      Crv   = TopOpeBRepDS_Curve(C3d, tolreached);
      Icurv = DStr.AddCurve(Crv);

      stripe->SetCurve(Icurv, isfirst);
      stripe->SetParameters(isfirst, Pardeb, Parfin);
      stripe->ChangePCurve(isfirst) = PCurv;
      stripe->SetIndexPoint(Ivtx, isfirst, 1);
      stripe->SetIndexPoint(Ivtx, isfirst, 2);
    }
  }
}

//=================================================================================================

void ChFi3d_Builder::PerformFilletOnVertex(const int Index)
{

  NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator It;
  occ::handle<ChFiDS_Stripe>                             stripe;
  occ::handle<ChFiDS_Spine>                              sp;
  const TopoDS_Vertex&                                   Vtx = myVDataMap.FindKey(Index);

  occ::handle<ChFiDS_SurfData> Fd;
  int                          i;
  bool                         nondegenere      = true;
  bool                         toujoursdegenere = true;
  bool                         isfirst          = false;
  for (It.Initialize(myVDataMap(Index)), i = 0; It.More(); It.Next(), i++)
  {
    stripe = It.Value();
    sp     = stripe->Spine();
    // SurfData and its CommonPoints,
    int sens                      = 0;
    int num                       = ChFi3d_IndexOfSurfData(Vtx, stripe, sens);
    isfirst                       = (sens == 1);
    Fd                            = stripe->SetOfSurfData()->Sequence().Value(num);
    const ChFiDS_CommonPoint& CV1 = Fd->Vertex(isfirst, 1);
    const ChFiDS_CommonPoint& CV2 = Fd->Vertex(isfirst, 2);
    // Is it always degenerated ?
    if (CV1.Point().IsEqual(CV2.Point(), 0))
    {
      nondegenere = false;
    }
    else
    {
      toujoursdegenere = false;
    }
  }

  // calcul du nombre de faces = nombre d'aretes
  /*  NCollection_List<TopoDS_Shape>::Iterator ItF,JtF,ItE;
    int nbf = 0, jf = 0;
    for (ItF.Initialize(myVFMap(Vtx)); ItF.More(); ItF.Next()){
      jf++;
      int kf = 1;
      const TopoDS_Shape& cur = ItF.Value();
      for (JtF.Initialize(myVFMap(Vtx)); JtF.More() && (kf < jf); JtF.Next(), kf++){
        if(cur.IsSame(JtF.Value())) break;
      }
      if(kf == jf) nbf++;
    }
    int nba=myVEMap(Vtx).Extent();
    for (ItE.Initialize(myVEMap(Vtx)); ItE.More(); ItE.Next()){
      const TopoDS_Edge& cur = TopoDS::Edge(ItE.Value());
      if (BRep_Tool::Degenerated(cur)) nba--;
    }
    nba=nba/2;*/
  int nba = ChFi3d_NumberOfSharpEdges(Vtx, myVEMap, myEFMap);

  if (nondegenere)
  { // Normal processing
    switch (i)
    {
      case 1: {
        if (sp->Status(isfirst) == ChFiDS_FreeBoundary)
        {
          return;
        }
        if (nba > 3)
        {
#ifdef OCCT_DEBUG // perf
          ChFi3d_InitChron(cl_performatend);
#endif
          PerformIntersectionAtEnd(Index);
#ifdef OCCT_DEBUG
          ChFi3d_ResultChron(cl_performatend, t_performatend);
#endif
        }
        else
        {
#ifdef OCCT_DEBUG // perf
          ChFi3d_InitChron(cl_perform1corner);
#endif
          if (MoreSurfdata(Index))
          {
            PerformMoreSurfdata(Index);
          }
          else
          {
            PerformOneCorner(Index);
          }
#ifdef OCCT_DEBUG // perf
          ChFi3d_ResultChron(cl_perform1corner, t_perform1corner);
#endif
        }
      }
      break;
      case 2: {
        if (nba > 3)
        {
#ifdef OCCT_DEBUG // perf
          ChFi3d_InitChron(cl_performmore3corner);
#endif
          PerformMoreThreeCorner(Index, i);
#ifdef OCCT_DEBUG // perf
          ChFi3d_ResultChron(cl_performmore3corner, t_performmore3corner);
#endif
        }
        else
        {
#ifdef OCCT_DEBUG // perf
          ChFi3d_InitChron(cl_perform2corner);
#endif
          PerformTwoCorner(Index);
#ifdef OCCT_DEBUG // perf
          ChFi3d_ResultChron(cl_perform2corner, t_perform2corner);
#endif
        }
      }
      break;
      case 3: {
        if (nba > 3)
        {
#ifdef OCCT_DEBUG // perf
          ChFi3d_InitChron(cl_performmore3corner);
#endif
          PerformMoreThreeCorner(Index, i);
#ifdef OCCT_DEBUG // perf
          ChFi3d_ResultChron(cl_performmore3corner, t_performmore3corner);
#endif
        }
        else
        {
#ifdef OCCT_DEBUG // perf
          ChFi3d_InitChron(cl_perform3corner);
#endif
          PerformThreeCorner(Index);
#ifdef OCCT_DEBUG // perf
          ChFi3d_ResultChron(cl_perform3corner, t_perform3corner);
#endif
        }
      }
      break;
      default: {
#ifdef OCCT_DEBUG // perf
        ChFi3d_InitChron(cl_performmore3corner);
#endif
        PerformMoreThreeCorner(Index, i);
#ifdef OCCT_DEBUG // perf
        ChFi3d_ResultChron(cl_performmore3corner, t_performmore3corner);
#endif
      }
    }
  }
  else
  { // Single case processing
    if (toujoursdegenere)
    {
      PerformSingularCorner(Index);
    }
    else
    {
      PerformMoreThreeCorner(Index, i); // Last chance...
    }
  }
}

//=================================================================================================

void ChFi3d_Builder::Reset()
{
  myRunOutSides.Clear();
  myRunOutCuts.Clear();
  done   = false;
  myWork = ChFi3d_WorkDone();
  myRidgePairs.clear();
  myFaceTools.Clear();
  myVDataMap.Clear();
  myOverflowed.Clear();
  myCapSurfaces.Clear();
  myRegul.Clear();
  myEVIMap.Clear();
  myFlat.Nullify();
  badstripes.Clear();
  badvertices.Clear();
  badvertexmessages.Clear();

  NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator itel;
  for (itel.Initialize(myListStripe); itel.More();)
  {
    if (!itel.Value()->Spine().IsNull())
    {
      itel.Value()->Reset();
      itel.Next();
    }
    else
    {
      myListStripe.Remove(itel);
    }
  }
}

//=================================================================================================

TopoDS_Shape ChFi3d_Builder::AsLaid(const TopoDS_Shape& theFace) const
{
  return myFlat.IsNull() || !myFlat->IsRecorded(theFace) ? theFace : myFlat->ValueLeaf(theFace);
}

//=================================================================================================

const NCollection_List<TopoDS_Shape>& ChFi3d_Builder::Generated(const TopoDS_Shape& EouV)
{
  myGenerated.Clear();
  if (EouV.IsNull())
  {
    return myGenerated;
  }
  if (EouV.ShapeType() != TopAbs_EDGE && EouV.ShapeType() != TopAbs_VERTEX)
  {
    return myGenerated;
  }
  if (myEVIMap.IsBound(EouV))
  {
    const NCollection_List<int>&    L = myEVIMap.Find(EouV);
    NCollection_List<int>::Iterator IL;
    for (IL.Initialize(L); IL.More(); IL.Next())
    {
      int                                      I  = IL.Value();
      const NCollection_List<TopoDS_Shape>&    LS = myCoup->NewFaces(I);
      NCollection_List<TopoDS_Shape>::Iterator ILS;
      for (ILS.Initialize(LS); ILS.More(); ILS.Next())
      {
        // a flat face laid on its plane is given as laid (ChFi3d_FlatOnPlanes); a lens taken out
        // is no face (ChFi3d_TakeOutLenses)
        const TopoDS_Shape aLaid = AsLaid(ILS.Value());
        if (!aLaid.IsNull())
        {
          myGenerated.Append(aLaid);
        }
      }
    }
  }
  return myGenerated;
}
