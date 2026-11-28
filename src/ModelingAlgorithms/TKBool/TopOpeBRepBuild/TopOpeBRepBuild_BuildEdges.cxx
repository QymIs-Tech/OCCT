// Created on: 1993-06-14
// Created by: Jean Yves LEBEY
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

#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2dAPI_ProjectPointOnCurve.hxx>
#include <Geom2dInt_GInter.hxx>
#include <Geom_Curve.hxx>
#include <Geom_Surface.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <IntRes2d_IntersectionSegment.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_HArray1.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_LinearVector.hxx>
#include <Precision.hxx>
#include <Standard_Integer.hxx>
#include <TopAbs.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopOpeBRepBuild_define.hxx>
#include <TopOpeBRepBuild_EdgeBuilder.hxx>
#include <TopOpeBRepBuild_PaveSet.hxx>
#include <TopOpeBRepDS_BuildTool.hxx>
#include <TopOpeBRepDS_Curve.hxx>
#include <TopOpeBRepDS_CurveExplorer.hxx>
#include <TopOpeBRepDS_CurveIterator.hxx>
#include <TopOpeBRepDS_HDataStructure.hxx>
#include <TopOpeBRepDS_PointIterator.hxx>
#include <TopOpeBRepTool_2d.hxx>
#include <TopTools_ShapeMapHasher.hxx>

#include <algorithm>
#include <cmath>

#ifdef OCCT_DEBUG
extern bool TopOpeBRepBuild_GettraceCU();
#endif

namespace
{
struct TopOpeBRepBuild_SurfaceCurve
{
  int                       Index;
  occ::handle<Geom2d_Curve> PCurve;
  double                    FirstParameter;
  double                    LastParameter;
};

bool TopOpeBRepBuild_CurveRange(const TopOpeBRepDS_Curve&        theCurve,
                                const occ::handle<Geom2d_Curve>& thePCurve,
                                double&                          theFirst,
                                double&                          theLast)
{
  const auto isValidRange = [](const double theRangeFirst, const double theRangeLast) {
    return theRangeFirst < theRangeLast && !Precision::IsInfinite(theRangeFirst)
           && !Precision::IsInfinite(theRangeLast);
  };

  if (theCurve.Range(theFirst, theLast) && isValidRange(theFirst, theLast))
  {
    return true;
  }
  if (!thePCurve.IsNull())
  {
    theFirst = thePCurve->FirstParameter();
    theLast  = thePCurve->LastParameter();
    if (isValidRange(theFirst, theLast))
    {
      return true;
    }
  }

  const occ::handle<Geom_Curve>& aCurve3d = theCurve.Curve();
  if (!aCurve3d.IsNull())
  {
    theFirst = aCurve3d->FirstParameter();
    theLast  = aCurve3d->LastParameter();
    return isValidRange(theFirst, theLast);
  }
  return false;
}

bool TopOpeBRepBuild_HasCompleteCoincidence(const Geom2dInt_GInter&    theIntersector,
                                            const Geom2dAdaptor_Curve& theFirstCurve,
                                            const Geom2dAdaptor_Curve& theSecondCurve,
                                            bool&                      theIsReversed)
{
  if (theIntersector.NbSegments() != 1)
  {
    return false;
  }

  const IntRes2d_IntersectionSegment& aSegment = theIntersector.Segment(1);
  if (!aSegment.HasFirstPoint() || !aSegment.HasLastPoint())
  {
    return false;
  }

  const double aFirstOnFirst  = aSegment.FirstPoint().ParamOnFirst();
  const double aLastOnFirst   = aSegment.LastPoint().ParamOnFirst();
  const double aFirstOnSecond = aSegment.FirstPoint().ParamOnSecond();
  const double aLastOnSecond  = aSegment.LastPoint().ParamOnSecond();
  const double aTolerance     = Precision::PConfusion();
  const bool   isComplete =
    std::abs(std::min(aFirstOnFirst, aLastOnFirst) - theFirstCurve.FirstParameter()) <= aTolerance
    && std::abs(std::max(aFirstOnFirst, aLastOnFirst) - theFirstCurve.LastParameter()) <= aTolerance
    && std::abs(std::min(aFirstOnSecond, aLastOnSecond) - theSecondCurve.FirstParameter())
         <= aTolerance
    && std::abs(std::max(aFirstOnSecond, aLastOnSecond) - theSecondCurve.LastParameter())
         <= aTolerance;
  if (isComplete)
  {
    theIsReversed = (aLastOnFirst - aFirstOnFirst) * (aLastOnSecond - aFirstOnSecond) < 0.0;
  }
  return isComplete;
}

bool TopOpeBRepBuild_FindCurveEnd(const occ::handle<TopOpeBRepDS_HDataStructure>& theHDS,
                                  const int                                       theCurveIndex,
                                  const bool                                      theCurveStart,
                                  int&                                            theGeometryIndex,
                                  bool&                                           theIsPoint)
{
  double aFirst, aLast;
  if (!TopOpeBRepBuild_CurveRange(theHDS->Curve(theCurveIndex), nullptr, aFirst, aLast))
  {
    return false;
  }

  const double aParameter    = theCurveStart ? aFirst : aLast;
  double       aBestDistance = RealLast();
  for (TopOpeBRepDS_PointIterator aPointIt(theHDS->CurvePoints(theCurveIndex)); aPointIt.More();
       aPointIt.Next())
  {
    const double aDistance = std::abs(aPointIt.Parameter() - aParameter);
    if (aDistance < aBestDistance)
    {
      aBestDistance    = aDistance;
      theGeometryIndex = aPointIt.Current();
      theIsPoint       = aPointIt.IsPoint();
    }
  }
  return aBestDistance <= Precision::PConfusion();
}

//! A cut of an existing edge at the end of a curve that is a part of it: its parameter on the edge
//! and the vertex the pieces on either side share.
struct TopOpeBRepBuild_EdgeCut
{
  double        Parameter;
  TopoDS_Vertex Vertex;
};

} // namespace

bool TopOpeBRepBuild_Builder::CutExistingEdge(
  const TopoDS_Edge&                              theEdge,
  const NCollection_List<int>&                    theCurves,
  const occ::handle<TopOpeBRepDS_HDataStructure>& theHDS)
{
  double anEdgeFirst = 0.0, anEdgeLast = 0.0;
  BRep_Tool::Range(theEdge, anEdgeFirst, anEdgeLast);
  TopoDS_Vertex aFirstVertex, aLastVertex;
  TopExp::Vertices(TopoDS::Edge(theEdge.Oriented(TopAbs_FORWARD)), aFirstVertex, aLastVertex);
  const double aTolerance = Precision::PConfusion();

  // the cuts: at each end of each curve, its vertex there and its parameter on the edge
  NCollection_List<TopOpeBRepBuild_EdgeCut> aCuts;
  const auto addCut = [&](const int theCurve, const bool theStart, const double theParameter) {
    int  aGeometry = 0;
    bool isPoint   = true;
    if (!TopOpeBRepBuild_FindCurveEnd(theHDS, theCurve, theStart, aGeometry, isPoint))
    {
      return false;
    }
    TopoDS_Vertex aVertex;
    if (std::abs(theParameter - anEdgeFirst) <= aTolerance)
    {
      aVertex = aFirstVertex;
    }
    else if (std::abs(theParameter - anEdgeLast) <= aTolerance)
    {
      aVertex = aLastVertex;
    }
    if (isPoint)
    {
      if (aVertex.IsNull())
      {
        aVertex = TopoDS::Vertex(NewVertex(aGeometry));
      }
      else
      {
        ChangeNewVertex(aGeometry) = aVertex;
      }
    }
    else if (aVertex.IsNull())
    {
      aVertex = TopoDS::Vertex(theHDS->Shape(aGeometry));
    }
    if (aVertex.IsNull())
    {
      return false;
    }
    for (const TopOpeBRepBuild_EdgeCut& aCut : aCuts)
    {
      if (std::abs(aCut.Parameter - theParameter) <= aTolerance)
      {
        // two curves ending at one cut share its vertex
        if (isPoint)
        {
          ChangeNewVertex(aGeometry) = aCut.Vertex;
        }
        return true;
      }
    }
    aCuts.Append({theParameter, aVertex});
    return true;
  };
  for (const int aCurve : theCurves)
  {
    const TopOpeBRepDS_Curve& aDSCurve = theHDS->Curve(aCurve);
    double                    aFrom = 0.0, aTo = 0.0;
    aDSCurve.ExistingEdgeRange(aFrom, aTo);
    // the start of the curve stands at the low end of its part unless it runs against the edge
    const bool isReversed = aDSCurve.IsExistingEdgeReversed();
    if (!addCut(aCurve, !isReversed, aFrom) || !addCut(aCurve, isReversed, aTo))
    {
      return false;
    }
  }
  bool hasFirst = false, hasLast = false;
  for (const TopOpeBRepBuild_EdgeCut& aCut : aCuts)
  {
    hasFirst = hasFirst || std::abs(aCut.Parameter - anEdgeFirst) <= aTolerance;
    hasLast  = hasLast || std::abs(aCut.Parameter - anEdgeLast) <= aTolerance;
  }
  if (!hasFirst)
  {
    aCuts.Append({anEdgeFirst, aFirstVertex});
  }
  if (!hasLast)
  {
    aCuts.Append({anEdgeLast, aLastVertex});
  }
  NCollection_Array1<TopOpeBRepBuild_EdgeCut> aSorted(1, aCuts.Extent());
  int                                         anIndex = 1;
  for (const TopOpeBRepBuild_EdgeCut& aCut : aCuts)
  {
    aSorted(anIndex++) = aCut;
  }
  std::sort(aSorted.begin(),
            aSorted.end(),
            [](const TopOpeBRepBuild_EdgeCut& theA, const TopOpeBRepBuild_EdgeCut& theB) {
              return theA.Parameter < theB.Parameter;
            });

  // the pieces between the cuts, made as SplitEdge1 makes the pieces of a split edge: a pave set of
  // the edge, each inner cut a pair of paves FORWARD and REVERSED so the pieces on both sides stay
  TopoDS_Shape aForward = theEdge;
  aForward.Orientation(TopAbs_FORWARD);
  TopOpeBRepBuild_PaveSet aPaves(aForward);
  for (int i = 1; i <= aSorted.Length(); ++i)
  {
    const bool isInner = aSorted(i).Parameter > anEdgeFirst + aTolerance
                         && aSorted(i).Parameter < anEdgeLast - aTolerance;
    if (!isInner)
    {
      continue;
    }
    for (const TopAbs_Orientation anOrientation : {TopAbs_FORWARD, TopAbs_REVERSED})
    {
      TopoDS_Shape aVertex = aSorted(i).Vertex;
      myBuildTool.Orientation(aVertex, anOrientation);
      aPaves.Append(new TopOpeBRepBuild_Pave(aVertex, aSorted(i).Parameter, false));
    }
  }
  TopOpeBRepBuild_PaveClassifier  aClassifier(aForward);
  TopOpeBRepBuild_EdgeBuilder     anEdgeBuilder(aPaves, aClassifier);
  NCollection_List<TopoDS_Shape>& aSplits = ChangeSplit(theEdge, TopAbs_IN);
  aSplits.Clear();
  MakeEdges(aForward, anEdgeBuilder, aSplits);
  if (aSplits.Extent() != aSorted.Length() - 1)
  {
    aSplits.Clear();
    return false;
  }
  BRep_Builder aBuilder;
  TopoDS_Wire  aPieces;
  aBuilder.MakeWire(aPieces);
  for (const TopoDS_Shape& aPiece : aSplits)
  {
    aBuilder.Add(aPieces, aPiece);
    double aPieceFirst = 0.0, aPieceLast = 0.0;
    BRep_Tool::Range(TopoDS::Edge(aPiece), aPieceFirst, aPieceLast);
    for (const int aCurve : theCurves)
    {
      double aFrom = 0.0, aTo = 0.0;
      theHDS->Curve(aCurve).ExistingEdgeRange(aFrom, aTo);
      // every piece inside the part of the curve: parts that overlap share their common pieces
      if (aPieceFirst >= aFrom - aTolerance && aPieceLast <= aTo + aTolerance)
      {
        TopoDS_Shape anOwn = aPiece;
        anOwn.Orientation(TopAbs_FORWARD);
        ChangeNewEdges(aCurve).Append(anOwn);
      }
    }
  }
  MarkSplit(theEdge, TopAbs_IN);
  myCoincidentEdges.Bind(theEdge, aPieces);
  return true;
}

//=================================================================================================

void TopOpeBRepBuild_Builder::BuildEdges(const int                                       iC,
                                         const occ::handle<TopOpeBRepDS_HDataStructure>& HDS)
{
#ifdef OCCT_DEBUG
  if (TopOpeBRepBuild_GettraceCU())
    std::cout << "\nBuildEdges on C " << iC << std::endl;
#endif
  const TopOpeBRepDS_Curve&                     C   = HDS->Curve(iC);
  const occ::handle<Geom_Curve>&                C3D = C.Curve();
  const occ::handle<TopOpeBRepDS_Interference>& I1  = C.GetSCI1();
  const occ::handle<TopOpeBRepDS_Interference>& I2  = C.GetSCI2();
  bool                                          nnn = C3D.IsNull() && I1.IsNull() && I2.IsNull();
  if (nnn)
  {
    return;
  }

  // the short curve of a stretch is built once: the long curve builds it first when it comes before
  // it
  if (!NewEdges(iC).IsEmpty())
  {
    for (const TopOpeBRepDS_CurveStretch& aStretchOf : HDS->DS().CurveStretches())
    {
      if (aStretchOf.Short == iC)
      {
        return;
      }
    }
  }

  if (C.EquivalentCurve() > 0 && C.EquivalentCurve() != iC)
  {
    const int aReferenceCurve = C.EquivalentCurve();
    if (NewEdges(aReferenceCurve).IsEmpty())
    {
      BuildEdges(aReferenceCurve, HDS);
    }
    ChangeNewEdges(iC) = NewEdges(aReferenceCurve);
    return;
  }

  if (!C.ExistingEdge().IsNull() && C.IsExistingEdgePart())
  {
    // its piece of the edge is given by CutExistingEdge
    return;
  }
  if (!C.ExistingEdge().IsNull() && myCoincidentEdges.IsBound(C.ExistingEdge())
      && myCoincidentEdges(C.ExistingEdge()).ShapeType() == TopAbs_WIRE)
  {
    // the whole edge already cut in pieces for the parts of other curves: the curve takes them all
    for (TopoDS_Iterator aPieceIt(myCoincidentEdges(C.ExistingEdge())); aPieceIt.More();
         aPieceIt.Next())
    {
      ChangeNewEdges(iC).Append(aPieceIt.Value());
    }
    return;
  }
  if (!C.ExistingEdge().IsNull())
  {
    if (!myCoincidentEdges.IsBound(C.ExistingEdge()))
    {
      TopoDS_Shape aCopiedEdge;
      myBuildTool.CopyEdge(C.ExistingEdge(), aCopiedEdge);
      for (TopExp_Explorer aVertexIt(C.ExistingEdge(), TopAbs_VERTEX); aVertexIt.More();
           aVertexIt.Next())
      {
        myBuildTool.AddEdgeVertex(C.ExistingEdge(), aCopiedEdge, aVertexIt.Current());
      }
      myCoincidentEdges.Bind(C.ExistingEdge(), aCopiedEdge);
    }
    TopoDS_Shape anEdge = myCoincidentEdges(C.ExistingEdge());
    anEdge.Orientation(TopAbs_FORWARD);
    ChangeNewEdges(iC).Append(anEdge);
    return;
  }

  TopoDS_Shape              anEdge;
  const TopOpeBRepDS_Curve& curC = HDS->Curve(iC);
  myBuildTool.MakeEdge(anEdge, curC, HDS->DS());
  TopOpeBRepBuild_PaveSet    PVS(anEdge);
  TopOpeBRepDS_PointIterator CPIT(HDS->CurvePoints(iC));
  FillVertexSet(CPIT, TopAbs_IN, PVS);
  // THE LONG CURVE OF A STRETCH IS CUT WHERE THE SHORT ONE ENDS: at the free ends of the edges of
  // the short curve, the vertices the two then share; the pieces between them are taken by the
  // edges of the short curve below
  const TopOpeBRepDS_CurveStretch* aStretch = nullptr;
  for (const TopOpeBRepDS_CurveStretch& aStretchOf : HDS->DS().CurveStretches())
  {
    if (aStretchOf.Long == iC)
    {
      aStretch = &aStretchOf;
      break;
    }
  }
  double aStretchLow    = 0.0;
  double aStretchHigh   = 0.0;
  bool   isStretchCut   = false;
  bool   isStretchRound = false;
  if (aStretch != nullptr && !C3D.IsNull())
  {
    if (NewEdges(aStretch->Short).IsEmpty())
    {
      BuildEdges(aStretch->Short, HDS);
    }
    NCollection_IndexedDataMap<TopoDS_Shape,
                               NCollection_List<TopoDS_Shape>,
                               TopTools_ShapeMapHasher>
      aVertexEdges;
    for (NCollection_List<TopoDS_Shape>::Iterator aShortIt(NewEdges(aStretch->Short));
         aShortIt.More();
         aShortIt.Next())
    {
      TopExp::MapShapesAndAncestors(aShortIt.Value(), TopAbs_VERTEX, TopAbs_EDGE, aVertexEdges);
    }
    NCollection_List<TopoDS_Shape> anEnds;
    for (int aVertexIndex = 1; aVertexIndex <= aVertexEdges.Extent(); ++aVertexIndex)
    {
      // a free end stands on one edge of the short curve; the vertices between its edges stand on
      // two
      if (aVertexEdges.FindFromIndex(aVertexIndex).Extent() == 1)
      {
        anEnds.Append(aVertexEdges.FindKey(aVertexIndex));
      }
    }
    if (anEnds.Extent() == 2)
    {
      double aParams[2]  = {0.0, 0.0};
      int    anEnd       = 0;
      bool   isOnCurve   = true;
      double aCurveFirst = C3D->FirstParameter();
      double aCurveLast  = C3D->LastParameter();
      double aRangeFirst = 0.0;
      double aRangeLast  = 0.0;
      if (curC.Range(aRangeFirst, aRangeLast))
      {
        aCurveFirst = aRangeFirst;
        aCurveLast  = aRangeLast;
      }
      for (NCollection_List<TopoDS_Shape>::Iterator anEndIt(anEnds); anEndIt.More();
           anEndIt.Next(), ++anEnd)
      {
        // projected within the curve: on a closed curve a point projects onto either turn
        const TopoDS_Vertex&        aVertex = TopoDS::Vertex(anEndIt.Value());
        GeomAPI_ProjectPointOnCurve aProjection(BRep_Tool::Pnt(aVertex),
                                                C3D,
                                                aCurveFirst,
                                                aCurveLast);
        if (aProjection.NbPoints() < 1)
        {
          isOnCurve = false;
          break;
        }
        aParams[anEnd] = aProjection.LowerDistanceParameter();
        // the vertex stands on the long curve within the distance it is found at
        if (aProjection.LowerDistance() > BRep_Tool::Tolerance(aVertex))
        {
          BRep_Builder().UpdateVertex(aVertex, aProjection.LowerDistance());
        }
      }
      if (isOnCurve && std::abs(aParams[1] - aParams[0]) > Precision::PConfusion())
      {
        anEnd = 0;
        for (NCollection_List<TopoDS_Shape>::Iterator anEndIt(anEnds); anEndIt.More();
             anEndIt.Next(), ++anEnd)
        {
          // a vertex cutting the curve ends the piece before it and begins the one after it
          for (const TopAbs_Orientation anOrientation : {TopAbs_REVERSED, TopAbs_FORWARD})
          {
            TopoDS_Shape aVertex = anEndIt.Value();
            myBuildTool.Orientation(aVertex, anOrientation);
            PVS.Append(new TopOpeBRepBuild_Pave(aVertex, aParams[anEnd], false));
          }
        }
        aStretchLow  = std::min(aParams[0], aParams[1]);
        aStretchHigh = std::max(aParams[0], aParams[1]);
        isStretchCut = true;
        // on a closed long curve the short one may stand across its origin: its ends then bound the
        // arc it leaves, told by where the middle of an edge of the short curve projects
        if (C3D->IsClosed())
        {
          double                         aShortFirst = 0.0;
          double                         aShortLast  = 0.0;
          const occ::handle<Geom_Curve>& aShortCurve =
            BRep_Tool::Curve(TopoDS::Edge(NewEdges(aStretch->Short).First()),
                             aShortFirst,
                             aShortLast);
          if (!aShortCurve.IsNull())
          {
            GeomAPI_ProjectPointOnCurve aMiddleOn(
              aShortCurve->Value(0.5 * (aShortFirst + aShortLast)),
              C3D,
              aCurveFirst,
              aCurveLast);
            if (aMiddleOn.NbPoints() > 0)
            {
              const double anAt = aMiddleOn.LowerDistanceParameter();
              isStretchRound    = anAt < aStretchLow || anAt > aStretchHigh;
            }
          }
        }
      }
    }
  }
  TopOpeBRepBuild_PaveClassifier VCL(anEdge);
  bool                           equalpar = PVS.HasEqualParameters();
  if (equalpar)
  {
    VCL.SetFirstParameter(PVS.EqualParameters());
  }
  bool closvert = PVS.ClosedVertices();
  VCL.ClosedVertices(closvert);
  PVS.InitLoop();
  if (!PVS.MoreLoop())
  {
    return;
  }
  TopOpeBRepBuild_EdgeBuilder     EDBU(PVS, VCL);
  NCollection_List<TopoDS_Shape>& EL = ChangeNewEdges(iC);
  MakeEdges(anEdge, EDBU, EL);
  NCollection_List<TopoDS_Shape>::Iterator It(EL);
  int                                      inewC = -1;
  for (; It.More(); It.Next())
  {
    TopoDS_Edge& newEdge = TopoDS::Edge(It.ChangeValue());
    myBuildTool.RecomputeCurves(curC, TopoDS::Edge(anEdge), newEdge, inewC, HDS);
    if (inewC != -1)
    {
      ChangeNewEdges(inewC).Append(newEdge);
    }
  }
  if (inewC != -1)
  {
    HDS->RemoveCurve(iC);
  }
  else
  {
    for (It.Initialize(EL); It.More(); It.Next())
    {
      TopoDS_Edge& newEdge = TopoDS::Edge(It.ChangeValue());
      myBuildTool.UpdateEdge(anEdge, newEdge);
    }
  }
  // the pieces of the long curve between the ends of the short one are its edges: one edge each,
  // shared by the faces of both curves
  if (isStretchCut && inewC == -1)
  {
    myCutStretches.Add(iC);
    NCollection_List<TopoDS_Shape> aKept;
    bool                           isShortLaid = false;
    for (It.Initialize(EL); It.More(); It.Next())
    {
      double aFirst = 0.0;
      double aLast  = 0.0;
      BRep_Tool::Range(TopoDS::Edge(It.Value()), aFirst, aLast);
      const double aMiddle  = 0.5 * (aFirst + aLast);
      const bool   isWithin = aMiddle > aStretchLow && aMiddle < aStretchHigh;
      if (isWithin == isStretchRound)
      {
        aKept.Append(It.Value());
        continue;
      }
      if (!isShortLaid)
      {
        for (NCollection_List<TopoDS_Shape>::Iterator aShortIt(NewEdges(aStretch->Short));
             aShortIt.More();
             aShortIt.Next())
        {
          aKept.Append(aShortIt.Value());
        }
        isShortLaid = true;
      }
    }
    EL = aKept;
  }
}

//=================================================================================================

void TopOpeBRepBuild_Builder::BuildEdges(const occ::handle<TopOpeBRepDS_HDataStructure>& HDS)
{
  TopOpeBRepDS_DataStructure& BDS = HDS->ChangeDS();

  myNewEdges.Clear();
  myCoincidentEdges.Clear();
  TopOpeBRepDS_CurveExplorer cex;

  NCollection_LinearVector<TopOpeBRepBuild_SurfaceCurve> aSurfaceCurves;
  for (int aSurfaceIndex = 1; aSurfaceIndex <= HDS->NbSurfaces(); ++aSurfaceIndex)
  {
    aSurfaceCurves.Clear();
    for (TopOpeBRepDS_CurveIterator aCurveIt(HDS->SurfaceCurves(aSurfaceIndex)); aCurveIt.More();
         aCurveIt.Next())
    {
      const occ::handle<Geom2d_Curve>& aPCurve = aCurveIt.PCurve();
      const TopOpeBRepDS_Curve&        aCurve  = HDS->Curve(aCurveIt.Current());
      if (aPCurve.IsNull() || aCurve.Curve().IsNull())
      {
        continue;
      }

      double aFirst, aLast;
      if (TopOpeBRepBuild_CurveRange(aCurve, aPCurve, aFirst, aLast))
      {
        aSurfaceCurves.Append({aCurveIt.Current(), aPCurve, aFirst, aLast});
      }
    }

    for (size_t aFirstIndex = 0; aFirstIndex < aSurfaceCurves.Size(); ++aFirstIndex)
    {
      for (size_t aSecondIndex = aFirstIndex + 1; aSecondIndex < aSurfaceCurves.Size();
           ++aSecondIndex)
      {
        const TopOpeBRepBuild_SurfaceCurve& aFirst  = aSurfaceCurves[aFirstIndex];
        const TopOpeBRepBuild_SurfaceCurve& aSecond = aSurfaceCurves[aSecondIndex];
        Geom2dAdaptor_Curve aFirstCurve(aFirst.PCurve, aFirst.FirstParameter, aFirst.LastParameter);
        Geom2dAdaptor_Curve aSecondCurve(aSecond.PCurve,
                                         aSecond.FirstParameter,
                                         aSecond.LastParameter);
        Geom2dInt_GInter    anIntersector(aFirstCurve,
                                       aSecondCurve,
                                       Precision::PConfusion(),
                                       Precision::PConfusion());
        bool                isReversed = false;
        if (TopOpeBRepBuild_HasCompleteCoincidence(anIntersector,
                                                   aFirstCurve,
                                                   aSecondCurve,
                                                   isReversed))
        {
          BDS.MergeEquivalentCurves(aFirst.Index, aSecond.Index, isReversed);
        }
      }
    }
  }

  for (cex.Init(BDS, false); cex.More(); cex.Next())
  {
    const int aCurveIndex = cex.Index();
    if (cex.Curve().EquivalentCurve() <= 0)
    {
      continue;
    }
    bool      isReversed = false;
    const int aRoot      = BDS.FindEquivalentCurve(aCurveIndex, isReversed);
    BDS.ChangeCurve(aCurveIndex).SetEquivalentCurve(aRoot, isReversed);
  }

  NCollection_DataMap<int, TopoDS_Shape> anEquivalentPointVertices;
  for (cex.Init(BDS, false); cex.More(); cex.Next())
  {
    const int aCurveIndex = cex.Index();
    for (int anEnd = 0; anEnd < 2; ++anEnd)
    {
      const bool isCurveStart     = (anEnd == 0);
      bool       isReferenceStart = false;
      const int  aReferenceCurve =
        BDS.FindEquivalentCurvePoint(aCurveIndex, isCurveStart, isReferenceStart);
      if (aReferenceCurve == aCurveIndex && isReferenceStart == isCurveStart)
      {
        continue;
      }

      const int aReference = 2 * aReferenceCurve + (isReferenceStart ? 0 : 1);
      if (anEquivalentPointVertices.IsBound(aReference))
      {
        continue;
      }

      int  aGeometryIndex = 0;
      bool isPoint        = false;
      if (TopOpeBRepBuild_FindCurveEnd(HDS,
                                       aReferenceCurve,
                                       isReferenceStart,
                                       aGeometryIndex,
                                       isPoint))
      {
        anEquivalentPointVertices.Bind(aReference,
                                       isPoint ? NewVertex(aGeometryIndex)
                                               : HDS->Shape(aGeometryIndex));
      }
    }
  }

  for (cex.Init(BDS, false); cex.More(); cex.Next())
  {
    const int aCurveIndex = cex.Index();
    for (int anEnd = 0; anEnd < 2; ++anEnd)
    {
      const bool isCurveStart     = (anEnd == 0);
      bool       isReferenceStart = false;
      const int  aReferenceCurve =
        BDS.FindEquivalentCurvePoint(aCurveIndex, isCurveStart, isReferenceStart);
      const int aReference = 2 * aReferenceCurve + (isReferenceStart ? 0 : 1);
      if (!anEquivalentPointVertices.IsBound(aReference))
      {
        continue;
      }

      int  aGeometryIndex = 0;
      bool isPoint        = false;
      if (TopOpeBRepBuild_FindCurveEnd(HDS, aCurveIndex, isCurveStart, aGeometryIndex, isPoint)
          && isPoint)
      {
        ChangeNewVertex(aGeometryIndex) = anEquivalentPointVertices(aReference);
      }
    }
  }

  for (cex.Init(BDS, false); cex.More(); cex.Next())
  {
    const int aCurveIndex     = cex.Index();
    const int aReferenceCurve = cex.Curve().EquivalentCurve();
    if (aReferenceCurve <= 0 || aReferenceCurve == aCurveIndex)
    {
      continue;
    }

    for (TopOpeBRepDS_PointIterator aPointIt(HDS->CurvePoints(aCurveIndex)); aPointIt.More();
         aPointIt.Next())
    {
      if (!aPointIt.IsPoint())
      {
        continue;
      }
      const int                 aPointIndex = aPointIt.Current();
      const TopOpeBRepDS_Point& aPoint      = HDS->Point(aPointIndex);
      for (TopOpeBRepDS_PointIterator aReferencePointIt(HDS->CurvePoints(aReferenceCurve));
           aReferencePointIt.More();
           aReferencePointIt.Next())
      {
        if (!aReferencePointIt.IsPoint())
        {
          continue;
        }
        const int                 aReferencePointIndex = aReferencePointIt.Current();
        const TopOpeBRepDS_Point& aReferencePoint      = HDS->Point(aReferencePointIndex);
        const double aTolerance = std::max(aPoint.Tolerance(), aReferencePoint.Tolerance());
        if (aPoint.Point().Distance(aReferencePoint.Point()) <= aTolerance)
        {
          ChangeNewVertex(aPointIndex) = NewVertex(aReferencePointIndex);
          break;
        }
      }
    }
  }

  int ick = 0;
  for (cex.Init(BDS, false); cex.More(); cex.Next())
  {
    int  ic = cex.Index();
    bool ck = cex.IsCurveKeep(ic);
    int  im = cex.Curve(ic).Mother();
    if (ck == 1 && im != 0 && ick == 0)
    {
      ick = ic;
      break;
    }
  }
  if (ick)
  {
    for (cex.Init(BDS, true); cex.More(); cex.Next())
    {
      int ic = cex.Index();
      BDS.RemoveCurve(ic);
    }
    BDS.ChangeNbCurves(ick - 1);
  }

  // the existing edges curves are parts of are cut at the ends of those curves first: each curve
  // takes its piece, the faces of the edge its pieces (the line of contact of a rounding along part
  // of the edge round the top of a boss as high as its radius over the plate)
  NCollection_DataMap<TopoDS_Shape, NCollection_List<int>, TopTools_ShapeMapHasher> aParts;
  for (cex.Init(BDS, false); cex.More(); cex.Next())
  {
    const TopOpeBRepDS_Curve& aCurve = cex.Curve(cex.Index());
    if (aCurve.Mother() == 0 && !aCurve.ExistingEdge().IsNull() && aCurve.IsExistingEdgePart())
    {
      if (!aParts.IsBound(aCurve.ExistingEdge()))
      {
        aParts.Bind(aCurve.ExistingEdge(), NCollection_List<int>());
      }
      aParts.ChangeFind(aCurve.ExistingEdge()).Append(cex.Index());
    }
  }
  for (NCollection_DataMap<TopoDS_Shape, NCollection_List<int>, TopTools_ShapeMapHasher>::Iterator
         aPartIt(aParts);
       aPartIt.More();
       aPartIt.Next())
  {
    if (!CutExistingEdge(TopoDS::Edge(aPartIt.Key()), aPartIt.Value(), HDS))
    {
      // an end with no geometry: the curves are built as edges of their own
      for (const int aCurve : aPartIt.Value())
      {
        BDS.ChangeCurve(aCurve).SetExistingEdge(TopoDS_Edge());
      }
    }
  }

  for (cex.Init(BDS, false); cex.More(); cex.Next())
  {
    int ic = cex.Index();
    int im = cex.Curve(ic).Mother();
    if (im != 0)
    {
      continue;
    }
    BuildEdges(ic, HDS);
  }

  int                      ip, np = HDS->NbPoints();
  NCollection_HArray1<int> tp(0, np, 0);
  for (cex.Init(BDS); cex.More(); cex.Next())
  {
#ifdef OCCT_DEBUG
//    const TopOpeBRepDS_Curve& C = cex.Curve();
#endif
    int                                                                ic = cex.Index();
    NCollection_List<occ::handle<TopOpeBRepDS_Interference>>::Iterator it(
      BDS.CurveInterferences(ic));
    for (; it.More(); it.Next())
    {
      const occ::handle<TopOpeBRepDS_Interference>& I = it.Value();
      {
        int               ig = I->Geometry();
        TopOpeBRepDS_Kind kg = I->GeometryType();
        if (kg == TopOpeBRepDS_POINT && ig <= np)
        {
          tp.ChangeValue(ig) = tp.Value(ig) + 1;
        }
      }
      {
        int               is = I->Support();
        TopOpeBRepDS_Kind ks = I->SupportType();
        if (ks == TopOpeBRepDS_POINT)
        {
          tp.ChangeValue(is) = tp.Value(is) + 1;
        }
      }
    }
  }
  int is, ns = BDS.NbShapes();
  for (is = 1; is <= ns; is++)
  {
    const TopoDS_Shape& S = BDS.Shape(is);
    if (S.IsNull())
    {
      continue;
    }
    bool test = (S.ShapeType() == TopAbs_EDGE);
    if (!test)
    {
      continue;
    }
    NCollection_List<occ::handle<TopOpeBRepDS_Interference>>::Iterator it(
      BDS.ShapeInterferences(is));
    for (; it.More(); it.Next())
    {
      const occ::handle<TopOpeBRepDS_Interference>& I = it.Value();
      {
        int               ig = I->Geometry();
        TopOpeBRepDS_Kind kg = I->GeometryType();
        if (kg == TopOpeBRepDS_POINT)
        {
          tp.ChangeValue(ig) = tp.Value(ig) + 1;
        }
      }
      {
        int               is1 = I->Support();
        TopOpeBRepDS_Kind ks  = I->SupportType();
        if (ks == TopOpeBRepDS_POINT)
        {
          tp.ChangeValue(is1) = tp.Value(is1) + 1;
        }
      }
    }
  }
  for (ip = 1; ip <= np; ip++)
  {
    if (tp.Value(ip) == 0)
    {
      BDS.RemovePoint(ip);
    }
  }
}

//=================================================================================================

bool TopOpeBRepBuild_Builder::IsStretchEdge(const int           iC,
                                            const TopoDS_Shape& E,
                                            bool&               theIsReversed) const
{
  for (const TopOpeBRepDS_CurveStretch& aStretch : myDataStructure->DS().CurveStretches())
  {
    if (aStretch.Long != iC || !myCutStretches.Contains(iC))
    {
      continue;
    }
    for (NCollection_List<TopoDS_Shape>::Iterator aShortIt(NewEdges(aStretch.Short));
         aShortIt.More();
         aShortIt.Next())
    {
      if (aShortIt.Value().IsSame(E))
      {
        theIsReversed = aStretch.IsReversed;
        return true;
      }
    }
  }
  return false;
}

//=================================================================================================

bool TopOpeBRepBuild_Builder::DropsStretchEdge(const TopoDS_Shape& theFace,
                                               const int           iC,
                                               const TopoDS_Shape& E) const
{
  for (const TopOpeBRepDS_CurveStretch& aStretch : myDataStructure->DS().CurveStretches())
  {
    if (!myCutStretches.Contains(aStretch.Long)
        || !myDataStructure->Shape(aStretch.Face).IsSame(theFace))
    {
      continue;
    }
    bool isReversed = false;
    if (aStretch.Short == iC || (aStretch.Long == iC && IsStretchEdge(iC, E, isReversed)))
    {
      return true;
    }
  }
  return false;
}

//=================================================================================================

occ::handle<Geom2d_Curve> TopOpeBRepBuild_Builder::StretchPCurve(
  const TopoDS_Shape&              theFace,
  const TopoDS_Shape&              E,
  const occ::handle<Geom2d_Curve>& theLongPCurve) const
{
  double                    aFirst = 0.0;
  double                    aLast  = 0.0;
  double                    aTol   = 0.0;
  occ::handle<Geom2d_Curve> aProjected =
    FC2D_CurveOnSurface(TopoDS::Edge(E), TopoDS::Face(theFace), aFirst, aLast, aTol);
  if (aProjected.IsNull())
  {
    // no curve projected: the caller lays the one the build tool gives
    return aProjected;
  }
  // on a periodic surface the projection may take another period than the long curve: moved onto it
  const occ::handle<Geom_Surface> aSurface = BRep_Tool::Surface(TopoDS::Face(theFace));
  if (theLongPCurve.IsNull() || aSurface.IsNull()
      || (!aSurface->IsUPeriodic() && !aSurface->IsVPeriodic())
      || Precision::IsInfinite(theLongPCurve->FirstParameter())
      || Precision::IsInfinite(theLongPCurve->LastParameter()))
  {
    return aProjected;
  }
  const gp_Pnt2d aMiddle   = aProjected->Value(0.5 * (aFirst + aLast));
  const double   anUPeriod = aSurface->IsUPeriodic() ? aSurface->UPeriod() : 0.0;
  const double   aVPeriod  = aSurface->IsVPeriodic() ? aSurface->VPeriod() : 0.0;
  gp_Vec2d       aBest(0.0, 0.0);
  double         aBestDist = RealLast();
  for (int aU = -1; aU <= 1; ++aU)
  {
    for (int aV = -1; aV <= 1; ++aV)
    {
      const gp_Vec2d                aShift(aU * anUPeriod, aV * aVPeriod);
      Geom2dAPI_ProjectPointOnCurve aNear(aMiddle.Translated(aShift),
                                          theLongPCurve,
                                          theLongPCurve->FirstParameter(),
                                          theLongPCurve->LastParameter());
      if (aNear.NbPoints() > 0 && aNear.LowerDistance() < aBestDist)
      {
        aBestDist = aNear.LowerDistance();
        aBest     = aShift;
      }
    }
  }
  if (aBest.Magnitude() > 0.0)
  {
    aProjected = occ::down_cast<Geom2d_Curve>(aProjected->Translated(aBest));
  }
  return aProjected;
}

//=================================================================================================

void TopOpeBRepBuild_Builder::LayCurveEdge(TopoDS_Shape&                    theFace,
                                           TopoDS_Shape&                    E,
                                           const int                        iC,
                                           const TopAbs_Orientation         theOrientation,
                                           const occ::handle<Geom2d_Curve>& thePCurve) const
{
  bool       isReversed = false;
  const bool isStretch  = IsStretchEdge(iC, E, isReversed);
  myBuildTool.Orientation(E,
                          isStretch && isReversed ? TopAbs::Reverse(theOrientation)
                                                  : theOrientation);
  if (!isStretch)
  {
    myBuildTool.PCurve(theFace, E, myDataStructure->Curve(iC), thePCurve);
    return;
  }
  const occ::handle<Geom2d_Curve> aStretched = StretchPCurve(theFace, E, thePCurve);
  myBuildTool.PCurve(theFace, E, aStretched.IsNull() ? thePCurve : aStretched);
}
