// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#include <BRepOffset_CapParts.hxx>

#include <Bnd_Box.hxx>
#include <BRep_Tool.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepBndLib.hxx>
#include <BRepLib_MakeFace.hxx>
#include <BRepLProp_SLProps.hxx>
#include <BRepOffset_Tool.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepTools.hxx>
#include <ChFi3d.hxx>
#include <ElSLib.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_ElementarySurface.hxx>
#include <Geom_Surface.hxx>
#include <gp_Pln.hxx>
#include <Message_ProgressScope.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_Map.hxx>
#include <Precision.hxx>
#include <ShapeAnalysis_Surface.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>

#include <algorithm>
#include <cmath>
#include <optional>
#include <vector>

using ShapeList     = BRepOffset_CapParts::ShapeList;
using ShapeMap      = BRepOffset_CapParts::ShapeMap;
using ShapeToShapes = NCollection_IndexedDataMap<TopoDS_Shape, ShapeList, TopTools_ShapeMapHasher>;

//=================================================================================================

//! The curvature of <theFace> across <theEdge> at its middle, positive where the face curves
//! toward <theUp>; nothing where it is not defined.
static std::optional<double> curvatureAcross(const TopoDS_Edge& theEdge,
                                             const TopoDS_Face& theFace,
                                             const gp_Dir&      theAcross,
                                             const gp_Dir&      theUp)
{
  double                          aFirst = 0.0, aLast = 0.0;
  const occ::handle<Geom2d_Curve> aPCurve =
    BRep_Tool::CurveOnSurface(theEdge, theFace, aFirst, aLast);
  if (aPCurve.IsNull())
  {
    return std::nullopt;
  }
  const gp_Pnt2d            aUV = aPCurve->Value(0.5 * (aFirst + aLast));
  const BRepAdaptor_Surface aSurface(theFace, false);
  BRepLProp_SLProps         aProps(aSurface, aUV.X(), aUV.Y(), 2, Precision::Confusion());
  if (!aProps.IsNormalDefined() || !aProps.IsCurvatureDefined())
  {
    return std::nullopt;
  }
  double aCurvature = aProps.MeanCurvature();
  if (!aProps.IsUmbilic())
  {
    gp_Dir aMaxDir, aMinDir;
    aProps.CurvatureDirections(aMaxDir, aMinDir);
    const double aCos = aMaxDir.Dot(theAcross);
    aCurvature = aProps.MaxCurvature() * aCos * aCos + aProps.MinCurvature() * (1.0 - aCos * aCos);
  }
  return aProps.Normal().Dot(theUp) < 0.0 ? -aCurvature : aCurvature;
}

//=================================================================================================

//! Whether the face <theBeyond>, tangent to the cap <theCap> along <theEdge>, does not fall away
//! from it: it curves up, as the fillet at the foot of a boss, or runs on along the surface of the
//! cap, as the other half of a top drawn in two; the fillet along the outline of a plate falls
//! away. Curved as at the edge all over its size, it stands off the cap or it does not.
static bool staysUp(const TopoDS_Edge& theEdge,
                    const TopoDS_Face& theCap,
                    const TopoDS_Face& theBeyond)
{
  double                          aFirst = 0.0, aLast = 0.0;
  const occ::handle<Geom2d_Curve> aPCurve =
    BRep_Tool::CurveOnSurface(theEdge, theCap, aFirst, aLast);
  if (aPCurve.IsNull())
  {
    return false;
  }
  gp_Pnt2d aUV;
  gp_Vec2d aDir;
  aPCurve->D1(0.5 * (aFirst + aLast), aUV, aDir);
  gp_Pnt aPoint;
  gp_Vec aDU, aDV;
  BRepAdaptor_Surface(theCap, false).D1(aUV.X(), aUV.Y(), aPoint, aDU, aDV);
  gp_Vec anUp = aDU ^ aDV;
  if (theCap.Orientation() == TopAbs_REVERSED)
  {
    anUp.Reverse();
  }
  const gp_Vec anAcross = anUp ^ (aDU * aDir.X() + aDV * aDir.Y());
  if (anAcross.SquareMagnitude() <= gp::Resolution())
  {
    return false;
  }
  const std::optional<double> aBeyondBends = curvatureAcross(theEdge, theBeyond, anAcross, anUp);
  const std::optional<double> aCapBends    = curvatureAcross(theEdge, theCap, anAcross, anUp);
  if (!aBeyondBends || !aCapBends)
  {
    return false;
  }
  const double aRise = *aBeyondBends - *aCapBends;
  Bnd_Box      aBox;
  BRepBndLib::Add(theBeyond, aBox, false);
  return !aBox.IsVoid() && 0.5 * aRise * aBox.SquareExtent() > -Precision::Confusion();
}

//=================================================================================================

NCollection_DynamicArray<BRepOffset_CapParts::Group> BRepOffset_CapParts::Groups(
  const TopoDS_Shape& theShape,
  const ShapeMap&     theCaps)
{
  ShapeToShapes anEF;
  TopExp::MapShapesAndAncestors(theShape, TopAbs_EDGE, TopAbs_FACE, anEF);
  NCollection_DynamicArray<Group>                        aGroups;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aGrouped;
  for (int i = 1; i <= theCaps.Extent(); ++i)
  {
    if (!aGrouped.Add(theCaps(i)))
    {
      continue;
    }
    Group     aGroup;
    ShapeList aWave;
    aWave.Append(theCaps(i));
    while (!aWave.IsEmpty())
    {
      const TopoDS_Face aCap = TopoDS::Face(aWave.First());
      aWave.RemoveFirst();
      aGroup.Caps.Append(aCap);
      for (TopExp_Explorer anExp(aCap, TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
        const ShapeList*   aFaces = anEF.Seek(anEdge);
        if (aFaces == nullptr || aFaces->Extent() != 2 || BRep_Tool::Degenerated(anEdge))
        {
          continue;
        }
        const TopoDS_Shape& aBeyond =
          aFaces->First().IsSame(aCap) ? aFaces->Last() : aFaces->First();
        if (theCaps.Contains(aBeyond))
        {
          if (aGrouped.Add(aBeyond))
          {
            aWave.Append(aBeyond);
          }
          continue;
        }
        switch (ChFi3d::DefineConnectType(anEdge,
                                          aCap,
                                          TopoDS::Face(aBeyond),
                                          Precision::Angular(),
                                          false))
        {
          case ChFiDS_Convex:
            ++aGroup.NbConvex;
            ++aGroup.NbFalling;
            break;
          case ChFiDS_Concave:
            ++aGroup.NbConcave;
            aGroup.Rising.Append(anEdge);
            break;
          case ChFiDS_Tangential:
            if (staysUp(anEdge, aCap, TopoDS::Face(aBeyond)))
            {
              aGroup.Tangent.Append(anEdge);
            }
            else
            {
              ++aGroup.NbFalling;
            }
            break;
          default:
            break;
        }
      }
    }
    aGroups.Append(aGroup);
  }
  return aGroups;
}

//=================================================================================================

//! The middle of the widest arc of the period <thePeriod> free of the parameters <theParameters>.
static double widestGap(std::vector<double> theParameters, const double thePeriod)
{
  for (double& aParameter : theParameters)
  {
    aParameter -= thePeriod * std::floor(aParameter / thePeriod);
  }
  std::sort(theParameters.begin(), theParameters.end());
  double aBest = 0.0, aWidest = -1.0;
  for (size_t i = 0; i < theParameters.size(); ++i)
  {
    const double aNext =
      i + 1 < theParameters.size() ? theParameters[i + 1] : theParameters.front() + thePeriod;
    if (aNext - theParameters[i] > aWidest)
    {
      aWidest = aNext - theParameters[i];
      aBest   = 0.5 * (aNext + theParameters[i]);
    }
  }
  return aBest;
}

//=================================================================================================

//! The surface of the cap <theCap> carried on past the body in the box <theBox>. A surface closed
//! round is taken whole, its seam turned away from the edges <theRising>: the outline of a cut the
//! seam crosses lies in two periods of the surface.
static TopoDS_Face carriedOn(const TopoDS_Face& theCap,
                             const Bnd_Box&     theBox,
                             const ShapeMap&    theRising)
{
  const BRepAdaptor_Surface aSurface(theCap, false);
  if (aSurface.GetType() == GeomAbs_Plane)
  {
    const gp_Pln aPlane  = aSurface.Plane();
    const gp_Pnt aMin    = theBox.CornerMin();
    const gp_Pnt aMax    = theBox.CornerMax();
    const gp_Pnt aCentre = 0.5 * (aMin.XYZ() + aMax.XYZ());
    const double aHalf   = aMin.Distance(aMax);
    double       aU = 0.0, aV = 0.0;
    ElSLib::Parameters(aPlane, aCentre, aU, aV);
    return BRepLib_MakeFace(aPlane, aU - aHalf, aU + aHalf, aV - aHalf, aV + aHalf).Face();
  }

  constexpr int THE_BY_SIZE_OF_FACE = 2;
  TopoDS_Face   anEnlarged;
  BRepOffset_Tool::EnLargeFace(theCap,
                               anEnlarged,
                               true,
                               false,
                               true,
                               true,
                               true,
                               THE_BY_SIZE_OF_FACE);
  TopLoc_Location           aLoc;
  occ::handle<Geom_Surface> aCarried = BRep_Tool::Surface(anEnlarged, aLoc);
  if (!aCarried->IsUPeriodic())
  {
    return anEnlarged;
  }
  std::vector<double> anUs;
  for (TopExp_Explorer anExp(theCap, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    double                          aFirst = 0.0, aLast = 0.0;
    const occ::handle<Geom2d_Curve> aPCurve =
      BRep_Tool::CurveOnSurface(TopoDS::Edge(anExp.Current()), theCap, aFirst, aLast);
    if (!theRising.Contains(anExp.Current()) || aPCurve.IsNull())
    {
      continue;
    }
    for (const double aPart : {0.0, 0.25, 0.5, 0.75, 1.0})
    {
      anUs.push_back(aPCurve->Value(aFirst + aPart * (aLast - aFirst)).X());
    }
  }
  double aUMin = 0.0, aUMax = 0.0, aVMin = 0.0, aVMax = 0.0;
  BRepTools::UVBounds(anEnlarged, aUMin, aUMax, aVMin, aVMax);
  double aSeam = widestGap(anUs, aCarried->UPeriod());
  if (aCarried->IsKind(STANDARD_TYPE(Geom_ElementarySurface)))
  {
    const occ::handle<Geom_ElementarySurface> aTurned =
      occ::down_cast<Geom_ElementarySurface>(aCarried->Copy());
    const gp_Ax3 aFrame = aTurned->Position();
    const gp_Vec aToSeam =
      gp_Vec(aFrame.XDirection()) * std::cos(aSeam) + gp_Vec(aFrame.YDirection()) * std::sin(aSeam);
    gp_Ax3 aTurnedFrame(aFrame.Location(), aFrame.Direction(), aToSeam);
    if (!aFrame.Direct())
    {
      aTurnedFrame.YReverse();
    }
    aTurned->SetPosition(aTurnedFrame);
    aCarried = aTurned;
    aSeam    = 0.0;
  }
  BRepLib_MakeFace aRound(aCarried,
                          aSeam,
                          aSeam + aCarried->UPeriod(),
                          aVMin,
                          aVMax,
                          Precision::Confusion());
  if (!aRound.IsDone())
  {
    return anEnlarged;
  }
  TopoDS_Face aFace = aRound.Face();
  aFace.Location(aLoc);
  return aFace;
}

//=================================================================================================

//! Whether <theFace1> and <theFace2> lie on one surface: one geometry, or two of one
//! kind, the first lying under the second face.
static bool isOnOneSurface(const TopoDS_Face& theFace1, const TopoDS_Face& theFace2)
{
  TopLoc_Location aLoc1, aLoc2;
  if (BRep_Tool::Surface(theFace1, aLoc1) == BRep_Tool::Surface(theFace2, aLoc2)
      && aLoc1.IsEqual(aLoc2))
  {
    return true;
  }
  const BRepAdaptor_Surface aSurface1(theFace1, false), aSurface2(theFace2, false);
  if (aSurface1.GetType() != aSurface2.GetType())
  {
    return false;
  }
  ShapeAnalysis_Surface aFeet(BRep_Tool::Surface(theFace1));
  double                aUMin = 0.0, aUMax = 0.0, aVMin = 0.0, aVMax = 0.0;
  BRepTools::UVBounds(theFace2, aUMin, aUMax, aVMin, aVMax);
  for (const double aPartU : {0.0, 0.3, 0.7, 1.0})
  {
    for (const double aPartV : {0.0, 0.5, 1.0})
    {
      const gp_Pnt aPoint =
        aSurface2.Value(aUMin + aPartU * (aUMax - aUMin), aVMin + aPartV * (aVMax - aVMin));
      aFeet.ValueOfUV(aPoint, Precision::Confusion());
      if (aFeet.Gap() > Precision::Confusion())
      {
        return false;
      }
    }
  }
  return true;
}

//=================================================================================================

//! The shapes <theShape> became in the split, itself where it is as it was.
static ShapeList imagesOf(BRepAlgoAPI_Splitter& theSplit, const TopoDS_Shape& theShape)
{
  ShapeList anImages = theSplit.Modified(theShape);
  if (anImages.IsEmpty() && !theSplit.IsDeleted(theShape))
  {
    anImages.Append(theShape);
  }
  return anImages;
}

//=================================================================================================

//! Makes the caps of <thePart> lying on one surface one face each: a wall is held by an edge of one
//! cap only, where a cap and a cut beside it would leave the edge between them standing in the
//! opening. The edges of the outline of a cut <theCuts> are joined where they run on one line, as
//! the body gone from the other side of the cut had split them; every other edge and vertex is
//! kept. Returns the history of the change.
static occ::handle<BRepTools_History> uniteCaps(BRepOffset_CapParts::Part& thePart,
                                                const ShapeMap&            theCuts)
{
  ShapeMap aCaps;
  for (ShapeList::Iterator anIt(thePart.Caps); anIt.More(); anIt.Next())
  {
    aCaps.Add(anIt.Value());
  }
  ShapeToShapes anEF;
  TopExp::MapShapesAndAncestors(thePart.Body, TopAbs_EDGE, TopAbs_FACE, anEF);
  ShapeUpgrade_UnifySameDomain aUnify(thePart.Body, true, true, true);
  aUnify.SetSafeInputMode(true);
  ShapeMap aFreed;
  for (int i = 1; i <= aCaps.Extent(); ++i)
  {
    if (theCuts.Contains(aCaps(i)))
    {
      TopExp::MapShapes(aCaps(i), TopAbs_VERTEX, aFreed);
    }
  }
  for (int i = 1; i <= anEF.Extent(); ++i)
  {
    const ShapeList& aFaces = anEF(i);
    if (aFaces.Extent() == 2 && aCaps.Contains(aFaces.First()) && aCaps.Contains(aFaces.Last())
        && isOnOneSurface(TopoDS::Face(aFaces.First()), TopoDS::Face(aFaces.Last())))
    {
      TopExp::MapShapes(anEF.FindKey(i), TopAbs_VERTEX, aFreed);
    }
    else
    {
      aUnify.KeepShape(anEF.FindKey(i));
    }
  }
  if (aFreed.IsEmpty())
  {
    return new BRepTools_History;
  }
  for (TopExp_Explorer anExp(thePart.Body, TopAbs_VERTEX); anExp.More(); anExp.Next())
  {
    if (!aFreed.Contains(anExp.Current()))
    {
      aUnify.KeepShape(anExp.Current());
    }
  }
  aUnify.Build();
  const occ::handle<BRepTools_History> aHistory = aUnify.History();
  ShapeMap                             aUnited;
  for (int i = 1; i <= aCaps.Extent(); ++i)
  {
    const ShapeList& anImages = aHistory->Modified(aCaps(i));
    if (anImages.IsEmpty())
    {
      aUnited.Add(aCaps(i));
    }
    for (ShapeList::Iterator anIt(anImages); anIt.More(); anIt.Next())
    {
      aUnited.Add(anIt.Value());
    }
  }
  thePart.Body = aUnify.Shape();
  thePart.Caps.Clear();
  for (TopExp_Explorer anExp(thePart.Body, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    if (aUnited.Contains(anExp.Current()))
    {
      thePart.Caps.Append(anExp.Current());
    }
  }
  return aHistory;
}

//=================================================================================================

bool BRepOffset_CapParts::cut(const TopoDS_Shape&          theShape,
                              const ShapeMap&              theCaps,
                              const Cuts&                  theTools,
                              const ShapeMap&              theRising,
                              const ShapeMap&              theTangent,
                              Cuts&                        theAtEdges,
                              bool&                        theAreAllAtEdges,
                              const Message_ProgressRange& theRange)
{
  myParts.Clear();
  myBetween.Clear();
  myHistory.Nullify();
  theAtEdges.Clear();
  theAreAllAtEdges = true;

  ShapeList aBodies, aTools;
  aBodies.Append(theShape);
  for (const Cut& aTool : theTools)
  {
    aTools.Append(aTool.Face);
  }
  BRepAlgoAPI_Splitter aSplit;
  aSplit.SetArguments(aBodies);
  aSplit.SetTools(aTools);
  aSplit.SetNonDestructive(true);
  aSplit.Build(theRange);
  if (!aSplit.IsDone() || aSplit.HasErrors())
  {
    return false;
  }

  ShapeToShapes aFaceSolids;
  TopExp::MapShapesAndAncestors(aSplit.Shape(), TopAbs_FACE, TopAbs_SOLID, aFaceSolids);

  const auto anImagesOfAll = [&aSplit](const ShapeMap& theShapes) {
    ShapeMap aMap;
    for (int i = 1; i <= theShapes.Extent(); ++i)
    {
      const ShapeList anImages = imagesOf(aSplit, theShapes(i));
      for (ShapeList::Iterator anIt(anImages); anIt.More(); anIt.Next())
      {
        aMap.Add(anIt.Value());
      }
    }
    return aMap;
  };
  ShapeMap       aCaps    = anImagesOfAll(theCaps);
  const ShapeMap aRising  = anImagesOfAll(theRising);
  const ShapeMap aTangent = anImagesOfAll(theTangent);

  // the cuts: the pieces of the tools between two parts
  ShapeMap aCuts;
  bool     isParted = true;
  for (const Cut& aTool : theTools)
  {
    const ShapeList anImages = imagesOf(aSplit, aTool.Face);
    for (ShapeList::Iterator anIt(anImages); anIt.More(); anIt.Next())
    {
      Cut aCut                 = aTool;
      aCut.Face                = anIt.Value();
      const ShapeList* aSolids = aFaceSolids.Seek(aCut.Face);
      if (aSolids == nullptr || aCaps.Contains(aCut.Face))
      {
        continue;
      }
      isParted = isParted && aSolids->Extent() == 2 && !aSolids->First().IsSame(aSolids->Last());
      aCaps.Add(aCut.Face);
      aCuts.Add(aCut.Face);
      myBetween.Append(aCut);
      const ShapeMap& anEdges  = aCut.IsNormal ? aTangent : aRising;
      bool            isAtEdge = false;
      for (TopExp_Explorer anExp(aCut.Face, TopAbs_EDGE); anExp.More() && !isAtEdge; anExp.Next())
      {
        isAtEdge = anEdges.Contains(anExp.Current());
      }
      if (isAtEdge)
      {
        theAtEdges.Append(aCut);
      }
      else
      {
        theAreAllAtEdges = false;
      }
    }
  }
  if (theAtEdges.IsEmpty() || !isParted)
  {
    return false;
  }

  for (TopExp_Explorer aSolidExp(aSplit.Shape(), TopAbs_SOLID); aSolidExp.More(); aSolidExp.Next())
  {
    Part aPart;
    aPart.Source = aSolidExp.Current();
    aPart.Body   = aPart.Source;
    ShapeToShapes anEF;
    TopExp::MapShapesAndAncestors(aPart.Body, TopAbs_EDGE, TopAbs_FACE, anEF);
    for (TopExp_Explorer aFaceExp(aPart.Body, TopAbs_FACE); aFaceExp.More(); aFaceExp.Next())
    {
      const TopoDS_Face& aFace = TopoDS::Face(aFaceExp.Current());
      if (!aCaps.Contains(aFace))
      {
        continue;
      }
      // a cap running on smoothly into a wall has no edge of its own to hold the wall by; only a
      // cut can bring such a neighbour, the caps of the body keep those they had
      for (TopExp_Explorer anExp(aFace, TopAbs_EDGE); aCuts.Contains(aFace) && anExp.More();
           anExp.Next())
      {
        const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
        if (BRep_Tool::Degenerated(anEdge))
        {
          continue;
        }
        for (ShapeList::Iterator anIt(anEF.FindFromKey(anEdge)); anIt.More(); anIt.Next())
        {
          if (!aCaps.Contains(anIt.Value())
              && ChFi3d::DefineConnectType(anEdge,
                                           aFace,
                                           TopoDS::Face(anIt.Value()),
                                           Precision::Angular(),
                                           false)
                   == ChFiDS_Tangential)
          {
            return false;
          }
        }
      }
      aPart.Caps.Append(aFace);
    }
    if (aPart.Caps.IsEmpty())
    {
      return false;
    }
    aPart.History = uniteCaps(aPart, aCuts);
    myParts.Append(aPart);
  }
  myHistory = aSplit.History();
  return myParts.Length() >= 2;
}

//=================================================================================================

//! Adds to <theTools> the face normal to the plane cap <theCap> along its edge <theEdge>, going
//! <theDepth> into the body.
static bool addNormalCut(const TopoDS_Face&         theCap,
                         const TopoDS_Shape&        theEdge,
                         const double               theDepth,
                         BRepOffset_CapParts::Cuts& theTools)
{
  const BRepAdaptor_Surface aSurface(theCap, false);
  if (aSurface.GetType() != GeomAbs_Plane)
  {
    return false;
  }
  const gp_Pln aPlane = aSurface.Plane();
  gp_Vec       anOut(aPlane.XAxis().Direction().Crossed(aPlane.YAxis().Direction()));
  if (theCap.Orientation() == TopAbs_REVERSED)
  {
    anOut.Reverse();
  }
  BRepPrimAPI_MakePrism aPrism(theEdge, anOut * -theDepth);
  if (!aPrism.IsDone() || aPrism.Shape().ShapeType() != TopAbs_FACE)
  {
    return false;
  }
  BRepOffset_CapParts::Cut aCut;
  aCut.Face     = aPrism.Shape();
  aCut.Cap      = theCap;
  aCut.IsNormal = true;
  theTools.Append(aCut);
  return true;
}

//=================================================================================================

bool BRepOffset_CapParts::Perform(const TopoDS_Shape&                    theShape,
                                  const ShapeMap&                        theCaps,
                                  const NCollection_DynamicArray<Group>& theGroups,
                                  const Message_ProgressRange&           theRange)
{
  myParts.Clear();
  myBetween.Clear();
  myHistory.Nullify();

  ShapeMap aRising, aTangent;
  for (const Group& aGroup : theGroups)
  {
    for (ShapeList::Iterator anIt(aGroup.Rising); anIt.More(); anIt.Next())
    {
      aRising.Add(anIt.Value());
    }
    for (ShapeList::Iterator anIt(aGroup.Tangent); anIt.More(); anIt.Next())
    {
      aTangent.Add(anIt.Value());
    }
  }
  if (aRising.IsEmpty() && aTangent.IsEmpty())
  {
    return false;
  }

  Bnd_Box aBox;
  BRepBndLib::Add(theShape, aBox, false);
  const double aDepth = std::sqrt(aBox.SquareExtent());
  ShapeList    aSources;
  Cuts         aTools;
  for (const Group& aGroup : theGroups)
  {
    for (ShapeList::Iterator aCap(aGroup.Caps); aCap.More(); aCap.Next())
    {
      const TopoDS_Face& aCapFace = TopoDS::Face(aCap.Value());
      bool               isToCut  = false;
      for (TopExp_Explorer anExp(aCapFace, TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        isToCut = isToCut || aRising.Contains(anExp.Current());
        if (aTangent.Contains(anExp.Current())
            && !addNormalCut(aCapFace, anExp.Current(), aDepth, aTools))
        {
          return false;
        }
      }
      for (ShapeList::Iterator anIt(aSources); anIt.More() && isToCut; anIt.Next())
      {
        isToCut = !isOnOneSurface(TopoDS::Face(anIt.Value()), aCapFace);
      }
      if (isToCut)
      {
        aSources.Append(aCapFace);
        Cut aCut;
        aCut.Face = carriedOn(aCapFace, aBox, aRising);
        aCut.Cap  = aCapFace;
        aTools.Append(aCut);
      }
    }
  }

  Message_ProgressScope aPS(theRange, "Cutting the body along its caps", 3);
  Cuts                  anAtEdges;
  bool                  areAllAtEdges = true;
  const bool            isCut =
    cut(theShape, theCaps, aTools, aRising, aTangent, anAtEdges, areAllAtEdges, aPS.Next());
  if (isCut && areAllAtEdges)
  {
    return true;
  }
  // a face crosses the body away from its edges too: the cuts at those edges alone are tried
  // first, as they leave the rest of the body whole
  if (anAtEdges.IsEmpty() || !aPS.More())
  {
    return false;
  }
  const Cuts aLocalTools = anAtEdges;
  if (cut(theShape, theCaps, aLocalTools, aRising, aTangent, anAtEdges, areAllAtEdges, aPS.Next()))
  {
    return true;
  }
  return isCut
         && cut(theShape, theCaps, aTools, aRising, aTangent, anAtEdges, areAllAtEdges, aPS.Next());
}
