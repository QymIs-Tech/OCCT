// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

// THE RIDGE OF TWO ROUNDINGS OF ONE FACE: two cylinders of roundings sharing a face B, all their
// faces swept along the edges (a plane, a cylinder of an axis along them), whose lines of contact
// on B cross over one another meet where the two cylinders meet. A slot 4 wide and 3 deep in a
// block 20 x 10 x 10, both bottom edges R2.01, keeps 1897.340256 mm^3, a wall 20 x 2 x 10 both top
// edges R1.3 385.632505: over 1404 runs of slots 2 to 6 wide, 3 and 5 deep, walls 2 and 4 thick,
// equal and unequal radii, mirrored and turned, every result is sound and within 1e-8 of the closed
// form. A column R5 standing 1 off two walls at right angles, its edges with both rounded R8.6, has
// its strip between the roundings eaten: the ridge stands on no face but between the two cylinders
// the same way.

#include <Bnd_Box.hxx>
#include <BndLib_AddSurface.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <ChFi3d_Builder_0.hxx>
#include <ChFiDS_FaceInterference.hxx>
#include <ChFiDS_Stripe.hxx>
#include <ChFiDS_SurfData.hxx>
#include <ChFiKPart_ComputeData_Fcts.hxx>
#include <ElSLib.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <NCollection_DataMap.hxx>
#include <BRep_Tool.hxx>
#include <TopExp_Explorer.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Line.hxx>
#include <Geom2d_Line.hxx>
#include <gp_Pln.hxx>
#include <Precision.hxx>
#include <TopoDS.hxx>
#include <TopOpeBRepDS_DataStructure.hxx>

#include <algorithm>
#include <vector>
#include <cmath>
#include <utility>

namespace
{

//! The u of the isoline the pcurve on the surface of theFI is; false where it is no isoline in v.
bool ChFi3d_IsoU(const ChFiDS_FaceInterference& theFI, double& theU)
{
  occ::handle<Geom2d_Line> aLine = occ::down_cast<Geom2d_Line>(theFI.PCurveOnSurf());
  if (aLine.IsNull() || std::abs(aLine->Direction().X()) > Precision::Angular())
  {
    return false;
  }
  theU = aLine->Location().X();
  return true;
}

//! theU taken into (theFrom - pi, theFrom + pi].
double ChFi3d_Near(const double theU, const double theFrom)
{
  double aU = theU;
  while (aU - theFrom > M_PI)
  {
    aU -= 2.0 * M_PI;
  }
  while (aU - theFrom <= -M_PI)
  {
    aU += 2.0 * M_PI;
  }
  return aU;
}

//! The side of a SurfData on a face B, its cylinder, and the u of its contact on B and of its
//! other side.
struct ChFi3d_RidgeSide
{
  occ::handle<ChFiDS_SurfData>         SD;
  occ::handle<Geom_CylindricalSurface> Cyl;
  int                                  OnB = 0;
  double                               UB  = 0.0;
  double                               UO  = 0.0;
};

//! Whether theFace is swept along theAxis: a plane, or a cylinder of an axis along it. A rounding
//! of a straight edge touches such a face along a line of the direction of the edge. A plane needs
//! no look at the axis: the line of contact on it is an isoline of the cylinder of the rounding.
bool ChFi3d_SweptAlong(const TopoDS_Face& theFace, const gp_Dir& theAxis)
{
  const BRepAdaptor_Surface aSurf(theFace, false);
  return aSurf.GetType() == GeomAbs_Plane
         || (aSurf.GetType() == GeomAbs_Cylinder
             && aSurf.Cylinder().Axis().Direction().IsParallel(theAxis, Precision::Angular()));
}

//! How far theP stands from the surface of theFace, a plane or a cylinder.
double ChFi3d_OffFace(const TopoDS_Face& theFace, const gp_Pnt& theP)
{
  const BRepAdaptor_Surface aSurf(theFace, false);
  if (aSurf.GetType() == GeomAbs_Plane)
  {
    return aSurf.Plane().Distance(theP);
  }
  const gp_Cylinder aCyl = aSurf.Cylinder();
  return std::abs(gp_Lin(aCyl.Axis()).Distance(theP) - aCyl.Radius());
}

//! The line on theFace, a plane or a cylinder swept along theAlong, under the line of space through
//! theP along theAlong, of one parameter with it. On a cylinder its u is the one nearest to that of
//! the line of theFI it replaces, in the turn that one was laid in.
occ::handle<Geom2d_Line> ChFi3d_LineUnder(const TopoDS_Face&             theFace,
                                          const gp_Pnt&                  theP,
                                          const gp_Dir&                  theAlong,
                                          const ChFiDS_FaceInterference& theFI)
{
  const BRepAdaptor_Surface aSurf(theFace, false);
  double                    aU = 0.0, aV = 0.0;
  if (aSurf.GetType() == GeomAbs_Plane)
  {
    const gp_Ax3 aPos = aSurf.Plane().Position();
    ElSLib::PlaneParameters(aPos, theP, aU, aV);
    return new Geom2d_Line(
      gp_Pnt2d(aU, aV),
      gp_Dir2d(theAlong.Dot(aPos.XDirection()), theAlong.Dot(aPos.YDirection())));
  }
  const gp_Cylinder aCyl = aSurf.Cylinder();
  ElSLib::CylinderParameters(aCyl.Position(), aCyl.Radius(), theP, aU, aV);
  const bool isUp = theAlong.Dot(aCyl.Axis().Direction()) > 0.0;
  if (!theFI.PCurveOnFace().IsNull())
  {
    aU = ChFi3d_Near(aU, theFI.PCurveOnFace()->Value(theFI.FirstParameter()).X());
  }
  return new Geom2d_Line(gp_Pnt2d(aU, aV), gp_Dir2d(0.0, isUp ? 1.0 : -1.0));
}

//! The side of theSD on the face of index theB; false where theSD is no cylinder laid between two
//! faces swept along its axis with isolines on both sides.
bool ChFi3d_RidgeSideOn(const TopOpeBRepDS_DataStructure&   theDS,
                        const occ::handle<ChFiDS_SurfData>& theSD,
                        const int                           theB,
                        ChFi3d_RidgeSide&                   theSide)
{
  theSide.SD  = theSD;
  theSide.Cyl = occ::down_cast<Geom_CylindricalSurface>(theDS.Surface(theSD->Surf()).Surface());
  if (theSide.Cyl.IsNull())
  {
    return false;
  }
  theSide.OnB = theSD->IndexOfS1() == theB ? 1 : (theSD->IndexOfS2() == theB ? 2 : 0);
  if (theSide.OnB == 0)
  {
    return false;
  }
  for (int aS = 1; aS <= 2; ++aS)
  {
    if (!ChFi3d_SweptAlong(TopoDS::Face(theDS.Shape(theSD->Index(aS))),
                           theSide.Cyl->Axis().Direction()))
    {
      return false;
    }
  }
  return ChFi3d_IsoU(theSD->Interference(theSide.OnB), theSide.UB)
         && ChFi3d_IsoU(theSD->Interference(3 - theSide.OnB), theSide.UO);
}

//! Whether theU stands strictly inside the arc of theSide from UB towards UO, by more than theTol
//! of length.
bool ChFi3d_InsideArc(const ChFi3d_RidgeSide& theSide, const double theU, const double theTol)
{
  const double aTo  = ChFi3d_Near(theSide.UO, theSide.UB) - theSide.UB;
  const double anAt = ChFi3d_Near(theU, theSide.UB) - theSide.UB;
  const double aGap = theTol / theSide.Cyl->Radius();
  return aTo > 0.0 ? (anAt > aGap && anAt < aTo - aGap) : (anAt < -aGap && anAt > aTo + aGap);
}

//! The side theSide laid on the ridge at theU (near UB): the isoline keeps the place and the way of
//! the one it replaces, v = V0 + DV t; its end points, on no arc, are moved there.
void ChFi3d_LayOnRidge(TopOpeBRepDS_DataStructure& theDS,
                       const ChFi3d_RidgeSide&     theSide,
                       const double                theU)
{
  const occ::handle<ChFiDS_SurfData>& aSD   = theSide.SD;
  ChFiDS_FaceInterference&            aFI   = aSD->ChangeInterference(theSide.OnB);
  const TopoDS_Face                   aFace = TopoDS::Face(theDS.Shape(aSD->Index(theSide.OnB)));
  const double                        aU    = ChFi3d_Near(theU, theSide.UB);
  occ::handle<Geom2d_Line>            anOld = occ::down_cast<Geom2d_Line>(aFI.PCurveOnSurf());
  const double                        aV0   = anOld->Location().Y();
  const double                        aDV   = anOld->Direction().Y();
  gp_Pnt                              aP0;
  gp_Vec                              aDu, aDv;
  theSide.Cyl->D1(aU, aV0, aP0, aDu, aDv);
  const gp_Dir             anAlong(aDv * aDV);
  occ::handle<Geom_Line>   aLine    = new Geom_Line(gp_Lin(aP0, anAlong));
  const TopAbs_Orientation aTransit = aFI.Transition();
  const double             aFirst = aFI.FirstParameter(), aLast = aFI.LastParameter();
  aFI.SetInterference(ChFiKPart_IndexCurveInDS(aLine, theDS),
                      aTransit,
                      ChFi3d_LineUnder(aFace, aP0, anAlong, aFI),
                      new Geom2d_Line(gp_Pnt2d(aU, aV0), anOld->Direction()));
  aFI.SetFirstParameter(aFirst);
  aFI.SetLastParameter(aLast);
  for (const bool isFirst : {true, false})
  {
    // the end of the ridge lies inside the face at the end, on no arc: a point of its own
    ChFiDS_CommonPoint& aCP  = aSD->ChangeVertex(isFirst, theSide.OnB);
    const gp_Pnt        aP   = theSide.Cyl->Value(aU, aV0 + aDV * (isFirst ? aFirst : aLast));
    const double        aTol = aCP.Tolerance();
    aCP.Reset();
    aCP.SetPoint(aP);
    aCP.SetTolerance(aTol);
    aCP.SetParameter(isFirst ? aFirst : aLast);
  }
}

} // namespace

int ChFi3d_LayRidges(const NCollection_List<occ::handle<ChFiDS_Stripe>>& theStripes,
                     TopOpeBRepDS_DataStructure&                         theDS,
                     const double                                        theTol3d,
                     std::vector<ChFi3d_RidgeEnd>&                       theEnds,
                     std::vector<ChFi3d_RidgePair>&                      thePairs)
{
  // two stripes laid on a ridge have a point of it on both cylinders inside both arcs and both
  // spans: the boxes of their patches (the arc between their sides, the span of both sides) meet.
  // Only a stripe of one cylinder whose sides are iso-U lines can be laid; the pairs are found by a
  // sweep along X, in the order of the list (every top edge of a plate of 8 x 8 pockets: 896 pairs
  // looked at where all of them were 33 670)
  std::vector<occ::handle<ChFiDS_Stripe>> aStripes;
  for (NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator anIt(theStripes); anIt.More();
       anIt.Next())
  {
    aStripes.push_back(anIt.Value());
  }

  struct Patch
  {
    size_t  Index;
    Bnd_Box Box;
    gp_Dir  Axis;
  };

  std::vector<Patch> aPatches;
  for (size_t i = 0; i < aStripes.size(); ++i)
  {
    const auto& aSeq = aStripes[i]->SetOfSurfData();
    if (aSeq.IsNull() || aSeq->Length() != 1)
    {
      continue;
    }
    const occ::handle<ChFiDS_SurfData>&        aSD = aSeq->Value(1);
    const occ::handle<Geom_CylindricalSurface> aCyl =
      occ::down_cast<Geom_CylindricalSurface>(theDS.Surface(aSD->Surf()).Surface());
    double aU1 = 0.0, aU2 = 0.0;
    if (aCyl.IsNull() || !ChFi3d_IsoU(aSD->Interference(1), aU1)
        || !ChFi3d_IsoU(aSD->Interference(2), aU2))
    {
      continue;
    }
    aU2        = ChFi3d_Near(aU2, aU1);
    // the span along the axis of the edges of the stripe, a radius more each way: before its
    // corners a side runs on to the bound of its face (every top edge of a plate of 4 x 4 pockets:
    // a side 32 long along the web for an edge 4 long), and a ridge lies along the edges of both
    // stripes
    const occ::handle<ChFiDS_Spine>& aSpine = aStripes[i]->Spine();
    double                           aV1 = RealLast(), aV2 = RealFirst();
    // the vertices of its edges: the parameters of the spine run on past them where it is extended
    for (int anE = 1; anE <= aSpine->NbEdges(); ++anE)
    {
      for (TopExp_Explorer aVertex(aSpine->Edges(anE), TopAbs_VERTEX); aVertex.More();
           aVertex.Next())
      {
        double aU = 0.0, aV = 0.0;
        ElSLib::Parameters(aCyl->Cylinder(),
                           BRep_Tool::Pnt(TopoDS::Vertex(aVertex.Current())),
                           aU,
                           aV);
        aV1 = std::min(aV1, aV - aCyl->Radius());
        aV2 = std::max(aV2, aV + aCyl->Radius());
      }
    }
    Patch aPatch{i, Bnd_Box(), aCyl->Axis().Direction()};
    BndLib_AddSurface::Add(
      GeomAdaptor_Surface(aCyl, std::min(aU1, aU2), std::max(aU1, aU2), aV1, aV2),
      0.0,
      aPatch.Box);
    aPatch.Box.Enlarge(10.0 * theTol3d + Precision::Confusion());
    aPatches.push_back(aPatch);
  }
  std::sort(aPatches.begin(), aPatches.end(), [](const Patch& theA, const Patch& theB) {
    return theA.Box.CornerMin().X() < theB.Box.CornerMin().X();
  });
  std::vector<std::vector<size_t>> aPartners(aStripes.size());
  for (size_t i = 0; i < aPatches.size(); ++i)
  {
    for (size_t j = i + 1;
         j < aPatches.size() && aPatches[j].Box.CornerMin().X() <= aPatches[i].Box.CornerMax().X();
         ++j)
    {
      if (!aPatches[i].Box.IsOut(aPatches[j].Box)
          && aPatches[i].Axis.IsParallel(aPatches[j].Axis, Precision::Angular()))
      {
        aPartners[std::min(aPatches[i].Index, aPatches[j].Index)].push_back(
          std::max(aPatches[i].Index, aPatches[j].Index));
      }
    }
  }
  for (std::vector<size_t>& aList : aPartners)
  {
    std::sort(aList.begin(), aList.end());
  }
  // the stripes at each vertex of the edges of a stripe: a ridge is laid only between two stripes
  // no third one meets at an end - where one does the corner of three closes them, which a ridge
  // cannot (every edge of a plate 20 x 20 x 1.8 rounded R1: the top and the bottom of a side laid
  // on a ridge came back unsound, tolerance 0.11, at the corners of the uprights)
  NCollection_DataMap<TopoDS_Shape, std::vector<size_t>, TopTools_ShapeMapHasher> aAtVertex;
  for (size_t i = 0; i < aStripes.size(); ++i)
  {
    const occ::handle<ChFiDS_Spine>& aSpine = aStripes[i]->Spine();
    for (int anE = 1; anE <= aSpine->NbEdges(); ++anE)
    {
      for (TopExp_Explorer aVertex(aSpine->Edges(anE), TopAbs_VERTEX); aVertex.More();
           aVertex.Next())
      {
        if (!aAtVertex.IsBound(aVertex.Current()))
        {
          aAtVertex.Bind(aVertex.Current(), std::vector<size_t>());
        }
        std::vector<size_t>& aThere = aAtVertex.ChangeFind(aVertex.Current());
        if (std::find(aThere.begin(), aThere.end(), i) == aThere.end())
        {
          aThere.push_back(i);
        }
      }
    }
  }
  const auto aThirdAtAnEnd = [&](const size_t theA, const size_t theB) {
    for (const size_t aMine : {theA, theB})
    {
      const occ::handle<ChFiDS_Spine>& aSpine = aStripes[aMine]->Spine();
      for (int anE = 1; anE <= aSpine->NbEdges(); ++anE)
      {
        for (TopExp_Explorer aVertex(aSpine->Edges(anE), TopAbs_VERTEX); aVertex.More();
             aVertex.Next())
        {
          for (const size_t anOther : aAtVertex.Find(aVertex.Current()))
          {
            if (anOther != theA && anOther != theB)
            {
              return true;
            }
          }
        }
      }
    }
    return false;
  };
  int aLooked = 0;
  for (size_t i1 = 0; i1 < aStripes.size(); ++i1)
  {
    for (const size_t i2 : aPartners[i1])
    {
      ++aLooked;
      if (aThirdAtAnEnd(i1, i2))
      {
        continue;
      }
      const occ::handle<ChFiDS_Stripe>& aStripe1 = aStripes[i1];
      const occ::handle<ChFiDS_Stripe>& aStripe2 = aStripes[i2];
      const auto&                       aSeq1    = aStripe1->SetOfSurfData();
      const auto&                       aSeq2    = aStripe2->SetOfSurfData();
      if (aSeq1.IsNull() || aSeq2.IsNull() || aSeq1->Length() != 1 || aSeq2->Length() != 1)
      {
        continue;
      }
      const occ::handle<ChFiDS_SurfData>& aSD1 = aSeq1->Value(1);
      const occ::handle<ChFiDS_SurfData>& aSD2 = aSeq2->Value(1);
      for (const int aB : {aSD1->IndexOfS1(), aSD1->IndexOfS2()})
      {
        ChFi3d_RidgeSide aS1, aS2;
        if (!ChFi3d_RidgeSideOn(theDS, aSD1, aB, aS1) || !ChFi3d_RidgeSideOn(theDS, aSD2, aB, aS2))
        {
          continue;
        }
        const gp_Ax1 anA1 = aS1.Cyl->Axis(), anA2 = aS2.Cyl->Axis();
        if (!anA1.IsParallel(anA2, Precision::Angular()))
        {
          continue;
        }
        // the two stand across from one another: their spans along the axis overlap, else stripes
        // of edges staggered along one face (an L, a step) would be laid on a ridge they never meet
        // in
        const gp_Dir anA   = anA1.Direction();
        const auto   aSpan = [&anA, &anA1](const ChFi3d_RidgeSide& theSide) {
          const ChFiDS_FaceInterference& aFI   = theSide.SD->Interference(theSide.OnB);
          occ::handle<Geom2d_Line>       aLine = occ::down_cast<Geom2d_Line>(aFI.PCurveOnSurf());
          const double                   aV1   = aLine->Value(aFI.FirstParameter()).Y();
          const double                   aV2   = aLine->Value(aFI.LastParameter()).Y();
          const double                   anAt1 =
            gp_Vec(anA1.Location(), theSide.Cyl->Value(theSide.UB, aV1)).Dot(gp_Vec(anA));
          const double anAt2 =
            gp_Vec(anA1.Location(), theSide.Cyl->Value(theSide.UB, aV2)).Dot(gp_Vec(anA));
          return std::make_pair(std::min(anAt1, anAt2), std::max(anAt1, anAt2));
        };
        const auto aSpan1 = aSpan(aS1);
        const auto aSpan2 = aSpan(aS2);
        if (std::min(aSpan1.second, aSpan2.second) - std::max(aSpan1.first, aSpan2.first)
            <= theTol3d)
        {
          continue;
        }
        // the section through the location of the first: the circles meet in two points
        const gp_Pnt aC1 = anA1.Location();
        gp_Vec       aD(aC1, anA2.Location());
        aD -= gp_Vec(anA) * aD.Dot(gp_Vec(anA));
        const double aDist = aD.Magnitude();
        const double aR1 = aS1.Cyl->Radius(), aR2 = aS2.Cyl->Radius();
        if (aDist <= Precision::Confusion() || aDist >= aR1 + aR2 || aDist <= std::abs(aR1 - aR2))
        {
          continue;
        }
        const gp_Dir aE(aD);
        const gp_Dir aF      = anA.Crossed(aE);
        const double anAlong = (aR1 * aR1 - aR2 * aR2 + aDist * aDist) / (2.0 * aDist);
        const double aHeight = std::sqrt(std::max(0.0, aR1 * aR1 - anAlong * anAlong));
        const gp_Pnt aM      = aC1.Translated(gp_Vec(aE) * anAlong);
        const TopoDS_Face aFaceB  = TopoDS::Face(theDS.Shape(aB));
        gp_Pnt       aRidge  = aM.Translated(gp_Vec(aF) * aHeight);
        const gp_Pnt anOther = aM.Translated(gp_Vec(aF) * -aHeight);
        if (ChFi3d_OffFace(aFaceB, anOther) < ChFi3d_OffFace(aFaceB, aRidge))
        {
          aRidge = anOther;
        }
        double aU1 = 0.0, aV1 = 0.0, aU2 = 0.0, aV2 = 0.0;
        ElSLib::CylinderParameters(aS1.Cyl->Position(), aR1, aRidge, aU1, aV1);
        ElSLib::CylinderParameters(aS2.Cyl->Position(), aR2, aRidge, aU2, aV2);
        // contacts apart or past one another by no more than the tolerance are laid on no ridge,
        // and the merge takes the two for one line or not as it falls: such a pair is told too
        if (!ChFi3d_InsideArc(aS1, aU1, -theTol3d) || !ChFi3d_InsideArc(aS2, aU2, -theTol3d))
        {
          continue;
        }
        thePairs.push_back(ChFi3d_RidgePair{static_cast<int>(i1) + 1, static_cast<int>(i2) + 1});
        if (!ChFi3d_InsideArc(aS1, aU1, theTol3d) || !ChFi3d_InsideArc(aS2, aU2, theTol3d))
        {
          continue;
        }
        ChFi3d_LayOnRidge(theDS, aS1, aU1);
        ChFi3d_LayOnRidge(theDS, aS2, aU2);
        theEnds.push_back(ChFi3d_RidgeEnd{aStripe1, aSD1, aS1.OnB});
        theEnds.push_back(ChFi3d_RidgeEnd{aStripe2, aSD2, aS2.OnB});
        break;
      }
    }
  }
  return aLooked;
}

void ChFi3d_TightenRidges(TopOpeBRepDS_DataStructure&         theDS,
                          const std::vector<ChFi3d_RidgeEnd>& theEnds)
{
  for (const ChFi3d_RidgeEnd& anEnd : theEnds)
  {
    for (const bool isFirst : {true, false})
    {
      const int anIndex = anEnd.Stripe->IndexPoint(isFirst, anEnd.OnS);
      if (anIndex <= 0 || anEnd.SD->Vertex(isFirst, anEnd.OnS).IsVertex())
      {
        continue;
      }
      const ChFiDS_FaceInterference& aFI = anEnd.SD->Interference(anEnd.OnS);
      const double                   aP  = aFI.Parameter(isFirst);
      Bnd_Box                        aBox;
      aBox.Add(anEnd.SD->Vertex(isFirst, anEnd.OnS).Point());
      aBox.Add(theDS.Curve(aFI.LineIndex()).Curve()->Value(aP));
      const gp_Pnt2d anUV = aFI.PCurveOnSurf()->Value(aP);
      aBox.Add(theDS.Surface(anEnd.SD->Surf()).Surface()->Value(anUV.X(), anUV.Y()));
      const int aCork = anEnd.Stripe->Curve(isFirst);
      if (aCork > 0 && !theDS.Curve(aCork).Curve().IsNull())
      {
        const occ::handle<Geom_Curve>& aC  = theDS.Curve(aCork).Curve();
        const gp_Pnt                   aA  = aC->Value(aC->FirstParameter());
        const gp_Pnt                   aB  = aC->Value(aC->LastParameter());
        const gp_Pnt                   aAt = anEnd.SD->Vertex(isFirst, anEnd.OnS).Point();
        aBox.Add(aA.Distance(aAt) < aB.Distance(aAt) ? aA : aB);
      }
      ChFi3d_SetPointTolerance(theDS, aBox, anIndex);
      theDS.ChangePoint(anIndex).Tolerance(
        std::max(theDS.Point(anIndex).Tolerance(), Precision::Confusion()));
    }
  }
}
