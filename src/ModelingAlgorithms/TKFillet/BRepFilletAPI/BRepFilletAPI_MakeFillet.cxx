// Created on: 1994-06-17
// Created by: Modeling
// Copyright (c) 1994-1999 Matra Datavision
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

#include <BRepFilletAPI_MakeFillet.hxx>

#include <BRepFilletAPI_MadeAFace.hxx>
#include <BRepFilletAPI_G2Corner.hxx>
#include <BRepFilletAPI_TwinPieces.hxx>
#include <Message_ProgressScope.hxx>
#include <BRepFilletAPI_LipKeptOnItsEdge.hxx>
#include <Standard_ErrorHandler.hxx>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_BooleanOperation.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepTools_History.hxx>
#include <ChFi3d.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <ShapeAnalysis_Edge.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopoDS.hxx>
#include <ChFiDS_ErrorStatus.hxx>
#include <ChFiDS_FilSpine.hxx>
#include <ChFiDS_Spine.hxx>
#include <Geom_Surface.hxx>
#include <Law_Linear.hxx>
#include <Precision.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopOpeBRepBuild_HBuilder.hxx>
#include <TopOpeBRepDS_HDataStructure.hxx>

#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepTools_ReShape.hxx>
#include <BRep_Tool.hxx>
#include <ElCLib.hxx>
#include <ElSLib.hxx>
#include <GProp_GProps.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>

#include <BRep_TEdge.hxx>
#include <BRep_TVertex.hxx>
#include <NCollection_DataMap.hxx>

#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>

//! What theLay lays into theLaid; a fault of the kernel in it lays nothing, and the ways after it
//! go on.
template <class LayType>
static bool LaidOrNothing(BRepFilletAPI_LaidShape& theLaid, const LayType& theLay)
{
  try
  {
    OCC_CATCH_SIGNALS
    if (theLay())
    {
      return true;
    }
  }
  catch (const Standard_Failure&)
  {
  }
  theLaid.Clear();
  return false;
}

//=================================================================================================

BRepFilletAPI_MakeFillet::BRepFilletAPI_MakeFillet(const TopoDS_Shape&      S,
                                                   const ChFi3d_FilletShape FShape)
    : myBuilder(S, FShape),
      myBody(S)
{
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetParams(const double Tang,
                                         const double Tesp,
                                         const double T2d,
                                         const double TApp3d,
                                         const double TolApp2d,
                                         const double Fleche)
{
  myBuilder.SetParams(Tang, Tesp, T2d, TApp3d, TolApp2d, Fleche);
  myParams = Params{NbContours() == 0 ? ParamsGiven::BeforeEdges : ParamsGiven::AfterEdges,
                    Tang,
                    Tesp,
                    T2d,
                    TApp3d,
                    TolApp2d,
                    Fleche};
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetContinuity(const GeomAbs_Shape InternalContinuity,
                                             const double        AngleTol)
{
  myBuilder.SetContinuity(InternalContinuity, AngleTol);
  myContinuity = Continuity{InternalContinuity, AngleTol};
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::Add(const TopoDS_Edge& E)
{
  myBuilder.Add(E);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::Add(const double Radius, const TopoDS_Edge& E)
{
  // myBuilder.Add(Radius,E);
  myAskedRadii.Bind(E, gp_XY(Radius, Radius));
  myBuilder.Add(E);
  int IinC;
  int IC = myBuilder.Contains(E, IinC);
  if (IC)
  {
    SetAskedRadii(IC);
  }
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetTangentPropagation(const bool theToPropagate)
{
  myBuilder.SetTangentPropagation(theToPropagate);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetCornerSetback(const double theDistance)
{
  myBuilder.SetCornerSetback(theDistance);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetOverflow(const ChFi3d_Overflow theOverflow)
{
  myBuilder.SetOverflow(theOverflow);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetOverflow(const TopoDS_Edge&    theEdge,
                                           const ChFi3d_Overflow theOverflow)
{
  myBuilder.SetOverflow(theEdge, theOverflow);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetSection(const BlendFunc_SectionFamily& theFamily, const int IC)
{
  myBuilder.SetSection(theFamily, IC);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetRadiusTransition(const ChFiDS_RadiusTransition theTransition,
                                                   const int                     IC)
{
  myBuilder.SetRadiusTransition(theTransition, IC);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetAskedRadii(const int IC)
{
  for (int j = 1; j <= myBuilder.Value(IC)->NbEdges(); j++)
  {
    if (const gp_XY* aR = myAskedRadii.Seek(myBuilder.Value(IC)->Edges(j)))
    {
      if (aR->X() == aR->Y())
      {
        SetRadius(aR->X(), IC, j);
      }
      else
      {
        SetRadius(aR->X(), aR->Y(), IC, j);
      }
    }
  }
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::AddLegs(const double       First,
                                       const double       Second,
                                       const TopoDS_Edge& E,
                                       const TopoDS_Face& F)
{
  myBuilder.AddLegs(First, Second, E, F);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::Add(const double R1, const double R2, const TopoDS_Edge& E)
{
  myAskedRadii.Bind(E, gp_XY(R1, R2));
  myBuilder.Add(E);
  int IinC;
  int IC = myBuilder.Contains(E, IinC);
  if (IC)
  {
    SetAskedRadii(IC);
  }
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::Add(const occ::handle<Law_Function>& L, const TopoDS_Edge& E)
{
  // myBuilder.Add(L,E);
  myBuilder.Add(E);
  int IinC;
  int IC = myBuilder.Contains(E, IinC);
  if (IC)
  {
    SetRadius(L, IC, IinC);
  }
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::Add(const NCollection_Array1<gp_Pnt2d>& UandR, const TopoDS_Edge& E)
{
  myBuilder.Add(E);
  int IinC;
  int IC = myBuilder.Contains(E, IinC);
  if (IC)
  {
    SetRadius(UandR, IC, IinC);
  }
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetRadius(const double Radius, const int IC, const int IinC)
{
  gp_XY FirstUandR(0., Radius), LastUandR(1., Radius);
  myBuilder.SetRadius(FirstUandR, IC, IinC);
  myBuilder.SetRadius(LastUandR, IC, IinC);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetRadius(const double R1,
                                         const double R2,
                                         const int    IC,
                                         const int    IinC)
{
  double r1, r2;

  if (std::abs(R1 - R2) < Precision::Confusion())
  {
    r1 = r2 = (R1 + R2) * 0.5;
  }
  else
  {
    r1 = R1;
    r2 = R2;
  }
  gp_XY FirstUandR(0., r1), LastUandR(1., r2);
  myBuilder.SetRadius(FirstUandR, IC, IinC);
  myBuilder.SetRadius(LastUandR, IC, IinC);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetRadius(const occ::handle<Law_Function>& L,
                                         const int                        IC,
                                         const int                        IinC)
{
  myBuilder.SetRadius(L, IC, IinC);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetRadius(const NCollection_Array1<gp_Pnt2d>& UandR,
                                         const int                           IC,
                                         const int                           IinC)
{
  if (UandR.Length() == 1)
  {
    SetRadius(UandR(UandR.Lower()).Y(), IC, IinC);
  }
  else if (UandR.Length() == 2)
  {
    SetRadius(UandR(UandR.Lower()).Y(), UandR(UandR.Upper()).Y(), IC, IinC);
  }
  else
  {
    double Uf = UandR(UandR.Lower()).X();
    double Ul = UandR(UandR.Upper()).X();
    for (int i = UandR.Lower(); i <= UandR.Upper(); i++)
    {
      double Ucur = UandR(i).X();
      Ucur        = (Ucur - Uf) / (Ul - Uf);
      gp_XY newUandR(Ucur, UandR(i).Y());
      myBuilder.SetRadius(newUandR, IC, IinC);
    }
  }
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::IsConstant(const int IC)
{
  return myBuilder.IsConstant(IC);
}

//=================================================================================================

double BRepFilletAPI_MakeFillet::Radius(const int IC)
{
  return myBuilder.Radius(IC);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::ResetContour(const int IC)
{
  myBuilder.ResetContour(IC);
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::IsConstant(const int IC, const TopoDS_Edge& E)
{
  return myBuilder.IsConstant(IC, E);
}

//=================================================================================================

double BRepFilletAPI_MakeFillet::Radius(const int IC, const TopoDS_Edge& E)
{
  return myBuilder.Radius(IC, E);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetRadius(const double Radius, const int IC, const TopoDS_Edge& E)
{
  myBuilder.SetRadius(Radius, IC, E);
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::GetBounds(const int IC, const TopoDS_Edge& E, double& F, double& L)
{
  return myBuilder.GetBounds(IC, E, F, L);
}

//=================================================================================================

occ::handle<Law_Function> BRepFilletAPI_MakeFillet::GetLaw(const int IC, const TopoDS_Edge& E)
{
  return myBuilder.GetLaw(IC, E);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetLaw(const int                        IC,
                                      const TopoDS_Edge&               E,
                                      const occ::handle<Law_Function>& L)
{
  myBuilder.SetLaw(IC, E, L);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetRadius(const double Radius, const int IC, const TopoDS_Vertex& V)
{
  myBuilder.SetRadius(Radius, IC, V);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::SetFilletShape(const ChFi3d_FilletShape FShape)
{
  myBuilder.SetFilletShape(FShape);
}

//=================================================================================================

ChFi3d_FilletShape BRepFilletAPI_MakeFillet::GetFilletShape() const
{
  return myBuilder.GetFilletShape();
}

//=================================================================================================

int BRepFilletAPI_MakeFillet::NbContours() const
{
  return myBuilder.NbElements();
}

//=================================================================================================

int BRepFilletAPI_MakeFillet::Contour(const TopoDS_Edge& E) const
{
  return myBuilder.Contains(E);
}

//=================================================================================================

int BRepFilletAPI_MakeFillet::NbEdges(const int I) const
{
  const occ::handle<ChFiDS_Spine>& Spine = myBuilder.Value(I);
  int                              n     = Spine->NbEdges();
  return n;
}

//=================================================================================================

const TopoDS_Edge& BRepFilletAPI_MakeFillet::Edge(const int I, const int J) const
{
  const occ::handle<ChFiDS_Spine>& Spine = myBuilder.Value(I);
  const TopoDS_Edge&               S     = Spine->Edges(J);
  return S;
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::Remove(const TopoDS_Edge& E)
{
  myBuilder.Remove(E);
}

//=================================================================================================

double BRepFilletAPI_MakeFillet::Length(const int IC) const
{
  return myBuilder.Length(IC);
}

//=================================================================================================

TopoDS_Vertex BRepFilletAPI_MakeFillet::FirstVertex(const int IC) const
{
  return myBuilder.FirstVertex(IC);
}

//=================================================================================================

TopoDS_Vertex BRepFilletAPI_MakeFillet::LastVertex(const int IC) const
{
  return myBuilder.LastVertex(IC);
}

//=================================================================================================

double BRepFilletAPI_MakeFillet::Abscissa(const int IC, const TopoDS_Vertex& V) const
{
  return myBuilder.Abscissa(IC, V);
}

//=================================================================================================

double BRepFilletAPI_MakeFillet::RelativeAbscissa(const int IC, const TopoDS_Vertex& V) const
{
  return myBuilder.RelativeAbscissa(IC, V);
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::ClosedAndTangent(const int IC) const
{
  return myBuilder.ClosedAndTangent(IC);
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::Closed(const int IC) const
{
  return myBuilder.Closed(IC);
}

//=================================================================================================

occ::handle<TopOpeBRepBuild_HBuilder> BRepFilletAPI_MakeFillet::Builder() const
{
  return myBuilder.Builder();
}

//=================================================================================================

double BRepFilletAPI_MakeFillet::OneRadiusOnEveryEdge()
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges, anAsked;
  TopExp::MapShapes(myBody, TopAbs_EDGE, anEdges);
  double aRadius = 0.0;
  for (int IC = 1; IC <= NbContours(); ++IC)
  {
    if (!IsConstant(IC)
        || (aRadius > 0.0 && std::abs(Radius(IC) - aRadius) > Precision::Confusion()))
    {
      return 0.0;
    }
    aRadius = Radius(IC);
    for (int J = 1; J <= NbEdges(IC); ++J)
    {
      anAsked.Add(Edge(IC, J));
    }
  }
  return anAsked.Extent() == anEdges.Extent() ? aRadius : 0.0;
}

//=================================================================================================
// A CONCAVE EDGE KEPT ON ITS SURFACE PAST ITS FACES WHERE THE FACE BEYOND GROWS: a straight concave
// edge between two planes rounded R, a contact of the ball off its face along the whole spine, the
// fill the walk refuses (the face beyond the far edge, convex to that face, must grow over the slot
// to where the cylinder crosses its plane; or both contacts off). The fill is laid directly: the
// section from the corner along each face to its contact, or to its far edge and on along the face
// beyond to the crossing, closed by the arc of the ball, swept along the spine and fused to the
// body; coplanar faces merged. A slot 4 x 3 from x = 8 in a block 20 x 10 x 10, its bottom edge
// R3.5 kept on its surface: the top grows to x = 8 + R - sqrt(R^2 - (R - h)^2) = 8.035898,
// 1906.229017617 mm^3, the closed form; R4.01, past the wall and the bottom, the opposite wall cut:
// 1914.075797835.

namespace
{
//! The outward normal of a plane face; false for a face that is no plane.
bool FillPlaneOut(const TopoDS_Face& theFace, gp_Dir& theOut, gp_Pln& thePlane)
{
  BRepAdaptor_Surface aS(theFace, false);
  if (aS.GetType() != GeomAbs_Plane)
  {
    return false;
  }
  thePlane = aS.Plane();
  theOut   = thePlane.Axis().Direction();
  if (!thePlane.Direct())
  {
    theOut.Reverse();
  }
  if (theFace.Orientation() == TopAbs_REVERSED)
  {
    theOut.Reverse();
  }
  return true;
}

//! At how many of three stations of the spine, a tenth in from either end and its middle, theAt
//! carried along it lies off theFace: inside the ends, so a point on the edge of a face that ends
//! with the spine (the rim of a pocket) is told by the face, not by its edge.
int FillOffAt(const TopoDS_Face& theFace, const gp_Pnt& theAt, const gp_Vec& theAlong)
{
  int          anOff = 0;
  const gp_Pln aPln  = BRepAdaptor_Surface(theFace, false).Plane();
  for (const double aShare : {0.1, 0.5, 0.9})
  {
    const gp_Pnt aThere = theAt.Translated(theAlong * aShare);
    double       aU = 0.0, aV = 0.0;
    ElSLib::Parameters(aPln, aThere, aU, aV);
    BRepClass_FaceClassifier aCl(theFace, gp_Pnt2d(aU, aV), Precision::Confusion());
    if (aCl.State() == TopAbs_OUT)
    {
      ++anOff;
    }
  }
  return anOff;
}

//! THE STRIP A FILL LIES ON IS HELD BY theFace WHOLE: the strip from theFrom to theTo across the
//! spine, theAlong long, lies in the face - every point of a grid of 5 x 3 inside it is in the face
//! - and no edge of the face enters it, so the face is the same plane strip along the whole spine
//! (a face lower over part of the spine, a notch or a pocket in it make it no strip). Three
//! stations told only where the contact stands, and a prism laid over a notch between them stood as
//! a fin over it.
bool FillStripHeld(const TopoDS_Face& theFace,
                   const gp_Pnt&      theFrom,
                   const gp_Pnt&      theTo,
                   const gp_Vec&      theAlong)
{
  const gp_Vec anAcross(theFrom, theTo);
  const double anAcrossSq = anAcross.SquareMagnitude();
  const double anAlongSq  = theAlong.SquareMagnitude();
  if (anAcrossSq <= Precision::SquareConfusion() || anAlongSq <= Precision::SquareConfusion())
  {
    return false;
  }
  const gp_Pln aPln = BRepAdaptor_Surface(theFace, false).Plane();
  for (int i = 1; i <= 5; ++i)
  {
    for (int j = 1; j <= 3; ++j)
    {
      const gp_Pnt aP = theFrom.Translated(anAcross * (j / 4.0) + theAlong * (i / 6.0));
      double       aU = 0.0, aV = 0.0;
      ElSLib::Parameters(aPln, aP, aU, aV);
      if (BRepClass_FaceClassifier(theFace, gp_Pnt2d(aU, aV), Precision::Confusion()).State()
          != TopAbs_IN)
      {
        return false;
      }
    }
  }
  // a share of the strip this near its border stands on it: the spine, the far line, the ends
  const double anInside = 1.e-7;
  for (TopExp_Explorer anExp(theFace, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
    for (int k = 0; k <= 16; ++k)
    {
      const double aT =
        aCurve.FirstParameter() + (aCurve.LastParameter() - aCurve.FirstParameter()) * k / 16.0;
      const gp_Vec aD(theFrom, aCurve.Value(aT));
      const double anA = aD.Dot(anAcross) / anAcrossSq;
      const double anL = aD.Dot(theAlong) / anAlongSq;
      if (anA > anInside && anA < 1.0 - anInside && anL > anInside && anL < 1.0 - anInside)
      {
        return false;
      }
    }
  }
  return true;
}

//! The volume of theShape, mm^3.
double FillVolume(const TopoDS_Shape& theShape)
{
  GProp_GProps aG;
  BRepGProp::VolumeProperties(theShape, aG);
  return aG.Mass();
}
} // namespace

static bool LayConcaveFillPastItsFaces(const TopoDS_Shape&      theBody,
                                       const TopoDS_Edge&       theSpine,
                                       const double             theR,
                                       BRepFilletAPI_LaidShape& theLaid)
{
  BRepAdaptor_Curve aSp(theSpine);
  if (aSp.GetType() != GeomAbs_Line || theR <= Precision::Confusion())
  {
    return false;
  }
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anE2F, aV2F;
  TopExp::MapShapesAndUniqueAncestors(theBody, TopAbs_EDGE, TopAbs_FACE, anE2F);
  TopExp::MapShapesAndUniqueAncestors(theBody, TopAbs_VERTEX, TopAbs_FACE, aV2F);
  if (!anE2F.Contains(theSpine) || anE2F.FindFromKey(theSpine).Extent() != 2)
  {
    return false;
  }
  TopoDS_Face aF[3] = {TopoDS_Face(),
                       TopoDS::Face(anE2F.FindFromKey(theSpine).First()),
                       TopoDS::Face(anE2F.FindFromKey(theSpine).Last())};
  gp_Dir      aN[3];
  gp_Pln      aPl[3];
  if (!FillPlaneOut(aF[1], aN[1], aPl[1]) || !FillPlaneOut(aF[2], aN[2], aPl[2])
      || ChFi3d::DefineConnectType(theSpine, aF[1], aF[2], Precision::Confusion(), false)
           != ChFiDS_Concave)
  {
    return false;
  }
  const gp_Pnt aP0 = aSp.Value(aSp.FirstParameter());
  const gp_Pnt aP1 = aSp.Value(aSp.LastParameter());
  const gp_Vec anAlong(aP0, aP1);
  const gp_Dir anA(anAlong);
  // the axis in the air, R in front of both planes; the contacts in the section through the start
  const double aC  = gp_Vec(aN[1]).Dot(gp_Vec(aN[2]));
  const gp_Pnt aC0 = aP0.Translated((gp_Vec(aN[1]) + gp_Vec(aN[2])) * (theR / (1.0 + aC)));
  gp_Pnt       aT[3];
  for (const int s : {1, 2})
  {
    aT[s] = aC0.Translated(gp_Vec(aN[s]) * -theR);
  }
  // the arc from the contact on face 1 (u = 0) to the contact on face 2 (u = theTo in (0, pi))
  gp_Ax2 aFrame(aC0, anA, gp_Dir(gp_Vec(aC0, aT[1])));
  double aTo = ElCLib::Parameter(gp_Circ(aFrame, theR), aT[2]);
  if (aTo > M_PI)
  {
    aFrame = gp_Ax2(aC0, anA.Reversed(), gp_Dir(gp_Vec(aC0, aT[1])));
    aTo    = ElCLib::Parameter(gp_Circ(aFrame, theR), aT[2]);
  }
  const gp_Circ aCirc(aFrame, theR);
  // each side: on its face, or off it along the whole spine, cut or grown by the face beyond
  bool   isOff[3] = {false, false, false};
  gp_Pnt anE0[3], aX[3];
  double aU[3]     = {0.0, 0.0, aTo};
  bool        isGrown   = false;
  TopoDS_Face aBeyondOf[3];
  bool   aGrows[3] = {false, false, false};
  for (const int s : {1, 2})
  {
    const int anOff = FillOffAt(aF[s], aT[s], anAlong);
    if (anOff != 0 && anOff != 3)
    {
      return false;
    }
    isOff[s] = anOff == 3;
    if (!isOff[s])
    {
      continue;
    }
    // the far edge: straight, along the spine, nearest the contact and nearer the spine than it
    TopoDS_Edge anE;
    double      aBest = RealLast();
    for (TopExp_Explorer anExp(aF[s], TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
      BRepAdaptor_Curve  aCurve(anEdge);
      if (anEdge.IsSame(theSpine) || aCurve.GetType() != GeomAbs_Line
          || !aCurve.Line().Direction().IsParallel(anA, Precision::Angular()))
      {
        continue;
      }
      const double aD = aCurve.Line().Distance(aT[s]);
      if (aD < aBest)
      {
        aBest   = aD;
        anE     = anEdge;
        anE0[s] = ElCLib::Value(ElCLib::Parameter(aCurve.Line(), aP0), aCurve.Line());
      }
    }
    if (anE.IsNull()
        || aSp.Line().Distance(anE0[s]) >= aSp.Line().Distance(aT[s]) - Precision::Confusion()
        || anE2F.FindFromKey(anE).Extent() != 2)
    {
      return false;
    }
    const TopoDS_Face aB =
      TopoDS::Face(anE2F.FindFromKey(anE).First().IsSame(aF[s]) ? anE2F.FindFromKey(anE).Last()
                                                                : anE2F.FindFromKey(anE).First());
    gp_Dir aBN;
    gp_Pln aBPl;
    if (!FillPlaneOut(aB, aBN, aBPl)
        || std::abs(gp_Vec(aBN).Dot(gp_Vec(anA))) > Precision::Angular())
    {
      return false;
    }
    // the one crossing of the arc with the plane beyond
    const double aD0   = gp_Vec(aBPl.Location(), aC0).Dot(gp_Vec(aBN));
    const double aXn   = gp_Vec(aFrame.XDirection()).Dot(gp_Vec(aBN));
    const double aYn   = gp_Vec(aFrame.YDirection()).Dot(gp_Vec(aBN));
    const double anAmp = std::hypot(aXn, aYn);
    if (anAmp * theR < std::abs(aD0))
    {
      return false;
    }
    int    aRoots = 0;
    double aRoot  = 0.0;
    for (const double aSign : {1.0, -1.0})
    {
      double aV = std::atan2(aYn, aXn) + aSign * std::acos(-aD0 / (theR * anAmp));
      while (aV < 0.0)
      {
        aV += 2.0 * M_PI;
      }
      while (aV >= 2.0 * M_PI)
      {
        aV -= 2.0 * M_PI;
      }
      if (aV > Precision::Angular() && aV < aTo - Precision::Angular())
      {
        ++aRoots;
        aRoot = aV;
      }
    }
    if (aRoots != 1)
    {
      return false;
    }
    aU[s] = aRoot;
    aX[s] = ElCLib::Value(aRoot, aCirc);
    // convex to its face, the face beyond grows to the crossing past the far edge; concave, the
    // crossing is on it
    const ChFiDS_TypeOfConcavity aBeyond =
      ChFi3d::DefineConnectType(anE, aF[s], aB, Precision::Confusion(), false);
    const gp_Pnt aHalf(0.5 * (aX[s].XYZ() + anE0[s].XYZ()));
    aBeyondOf[s] = aB;
    // the far edge runs the whole spine: a face beyond that ends or steps over part of it is no
    // strip
    for (const TopoDS_Vertex& anEnd : {TopExp::FirstVertex(anE), TopExp::LastVertex(anE)})
    {
      const double anAt =
        gp_Vec(aP0, BRep_Tool::Pnt(anEnd)).Dot(anAlong) / anAlong.SquareMagnitude();
      if (std::abs(anAt) > Precision::Confusion() && std::abs(anAt - 1.0) > Precision::Confusion())
      {
        return false;
      }
    }
    if (aBeyond == ChFiDS_Convex)
    {
      if (FillOffAt(aB, aX[s], anAlong) != 3 || FillOffAt(aB, aHalf, anAlong) != 3
          || aX[s].Distance(anE0[s]) <= Precision::Confusion())
      {
        return false;
      }
      isGrown   = true;
      aGrows[s] = true;
    }
    else if (aBeyond != ChFiDS_Concave || FillOffAt(aB, aX[s], anAlong) != 0)
    {
      return false;
    }
  }
  // only what the walk refuses: a face beyond that grows (one side, or both off)
  if (!isOff[1] && !isOff[2])
  {
    return false;
  }
  if (!isGrown && !(isOff[1] && isOff[2]))
  {
    return false;
  }
  if (aU[1] >= aU[2] - Precision::Angular())
  {
    return false;
  }
  // every face the fill lies on holds its strip whole along the spine: the face of a side to the
  // contact or to the far edge, and a face beyond that is cut to the crossing
  for (const int s : {1, 2})
  {
    if (!FillStripHeld(aF[s], aP0, isOff[s] ? anE0[s] : aT[s], anAlong)
        || (isOff[s] && !aGrows[s] && !FillStripHeld(aBeyondOf[s], anE0[s], aX[s], anAlong)))
    {
      return false;
    }
  }
  // the end faces: planes across the spine at both its vertices
  for (const TopoDS_Vertex& aV : {TopExp::FirstVertex(theSpine), TopExp::LastVertex(theSpine)})
  {
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aV2F.FindFromKey(aV)); anIt.More();
         anIt.Next())
    {
      const TopoDS_Face& anEnd = TopoDS::Face(anIt.Value());
      if (anEnd.IsSame(aF[1]) || anEnd.IsSame(aF[2]))
      {
        continue;
      }
      gp_Dir anEN;
      gp_Pln anEPl;
      if (!FillPlaneOut(anEnd, anEN, anEPl) || !anEN.IsParallel(anA, Precision::Angular()))
      {
        return false;
      }
    }
  }
  // the section: the corner, along face 1, the arc, along face 2 back to the corner
  std::vector<gp_Pnt> aPath;
  aPath.push_back(aP0);
  if (isOff[1])
  {
    aPath.push_back(anE0[1]);
  }
  aPath.push_back(isOff[1] ? aX[1] : aT[1]);
  const size_t anArcAt = aPath.size() - 1;
  aPath.push_back(isOff[2] ? aX[2] : aT[2]);
  if (isOff[2])
  {
    aPath.push_back(anE0[2]);
  }
  BRepBuilderAPI_MakeWire aWire;
  for (size_t i = 0; i < aPath.size(); ++i)
  {
    const gp_Pnt& aFrom = aPath[i];
    const gp_Pnt& aTo2  = aPath[(i + 1) % aPath.size()];
    if (aFrom.Distance(aTo2) <= Precision::Confusion())
    {
      return false;
    }
    if (i == anArcAt)
    {
      aWire.Add(BRepBuilderAPI_MakeEdge(aCirc, aU[1], aU[2]).Edge());
    }
    else
    {
      aWire.Add(BRepBuilderAPI_MakeEdge(aFrom, aTo2).Edge());
    }
  }
  if (!aWire.IsDone())
  {
    return false;
  }
  BRepBuilderAPI_MakeFace aSection(aWire.Wire(), true);
  if (!aSection.IsDone())
  {
    return false;
  }
  BRepPrimAPI_MakePrism aFill(aSection.Face(), anAlong);
  if (!aFill.IsDone())
  {
    return false;
  }
  const double aFillVolume = std::abs(FillVolume(aFill.Shape()));
  // the fill lies in the air: it meets the body only on faces
  BRepAlgoAPI_Common aMeet(theBody, aFill.Shape());
  if (!aMeet.IsDone() || aMeet.HasErrors()
      || std::abs(FillVolume(aMeet.Shape())) > 1.e-9 * aFillVolume)
  {
    return false;
  }
  BRepAlgoAPI_Fuse aFuse(theBody, aFill.Shape());
  if (!aFuse.IsDone() || aFuse.HasErrors())
  {
    return false;
  }
  // the coplanar faces merged; then, at each vertex of a far edge a grown face runs past, the two
  // edges along the line of the face beyond and the face at the end made one: only the faces
  // holding them are laid again, so a face the fill does not touch stays as it was
  ShapeUpgrade_UnifySameDomain aFaces(aFuse.Shape(), false, true, true);
  {
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aTouched;
    for (const int s : {1, 2})
    {
      aTouched.Add(aF[s]);
      if (!aBeyondOf[s].IsNull())
      {
        aTouched.Add(aBeyondOf[s]);
      }
    }
    for (const TopoDS_Vertex& aV : {TopExp::FirstVertex(theSpine), TopExp::LastVertex(theSpine)})
    {
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(aV2F.FindFromKey(aV)); anIt.More();
           anIt.Next())
      {
        aTouched.Add(anIt.Value());
      }
    }
    // a face the fill does not touch keeps its pieces as they were, coplanar with a neighbour or
    // not: the merge is held off across every edge of such a face (it keeps edges and vertices, not
    // faces)
    const auto aKeepEdgesOf = [&aFaces](const TopoDS_Shape& theFace) {
      for (TopExp_Explorer anEdge(theFace, TopAbs_EDGE); anEdge.More(); anEdge.Next())
      {
        aFaces.KeepShape(anEdge.Current());
      }
    };
    for (TopExp_Explorer anExp(theBody, TopAbs_FACE); anExp.More(); anExp.Next())
    {
      if (aTouched.Contains(anExp.Current()) || aFuse.IsDeleted(anExp.Current()))
      {
        continue;
      }
      const NCollection_List<TopoDS_Shape>& aFused = aFuse.Modified(anExp.Current());
      if (aFused.IsEmpty())
      {
        aKeepEdgesOf(anExp.Current());
      }
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(aFused); anIt.More(); anIt.Next())
      {
        aKeepEdgesOf(anIt.Value());
      }
    }
  }
  aFaces.Build();
  BRepTools_ReShape aJoin;
  {
    NCollection_IndexedDataMap<TopoDS_Shape,
                               NCollection_List<TopoDS_Shape>,
                               TopTools_ShapeMapHasher>
      aV2E;
    TopExp::MapShapesAndUniqueAncestors(aFaces.Shape(), TopAbs_VERTEX, TopAbs_EDGE, aV2E);
    for (int i = 1; i <= aV2E.Extent(); ++i)
    {
      const TopoDS_Vertex& aV     = TopoDS::Vertex(aV2E.FindKey(i));
      const gp_Pnt         aPV    = BRep_Tool::Pnt(aV);
      bool                 isPast = false;
      for (const int s : {1, 2})
      {
        // on the line of a grown far edge, at an end of the spine
        const double anAt  = gp_Vec(aP0, aPV).Dot(anAlong) / anAlong.SquareMagnitude();
        const bool   isEnd = std::abs(anAt) <= Precision::Confusion()
                             || std::abs(anAt - 1.0) <= Precision::Confusion();
        isPast =
          isPast
          || (aGrows[s] && isEnd && gp_Lin(anE0[s], anA).Distance(aPV) <= Precision::Confusion());
      }
      if (!isPast || aV2E(i).Extent() != 2)
      {
        continue;
      }
      const TopoDS_Edge anE1 = TopoDS::Edge(aV2E(i).First().Oriented(TopAbs_FORWARD));
      const TopoDS_Edge anE2 = TopoDS::Edge(aV2E(i).Last().Oriented(TopAbs_FORWARD));
      BRepAdaptor_Curve aC1(anE1), aC2(anE2);
      if (aC1.GetType() != GeomAbs_Line || aC2.GetType() != GeomAbs_Line
          || !aC1.Line().Direction().IsParallel(aC2.Line().Direction(), Precision::Angular()))
      {
        continue;
      }
      const TopoDS_Vertex aFrom =
        TopExp::FirstVertex(anE1).IsSame(aV) ? TopExp::LastVertex(anE1) : TopExp::FirstVertex(anE1);
      const TopoDS_Vertex aTo =
        TopExp::FirstVertex(anE2).IsSame(aV) ? TopExp::LastVertex(anE2) : TopExp::FirstVertex(anE2);
      // the one edge runs as the first did
      const bool  isAlong = TopExp::LastVertex(anE1).IsSame(aV);
      TopoDS_Edge aOne    = isAlong ? BRepBuilderAPI_MakeEdge(aFrom, aTo).Edge()
                                    : BRepBuilderAPI_MakeEdge(aTo, aFrom).Edge();
      aJoin.Replace(anE1, aOne);
      aJoin.Remove(anE2);
    }
  }
  const TopoDS_Shape aShape  = aJoin.Apply(aFaces.Shape());
  int                aSolids = 0;
  int                aShells = 0;
  for (TopExp_Explorer anExp(aShape, TopAbs_SOLID); anExp.More(); anExp.Next())
  {
    ++aSolids;
  }
  for (TopExp_Explorer anExp(aShape, TopAbs_SHELL); anExp.More(); anExp.Next())
  {
    ++aShells;
  }
  // one solid of one shell: a void under the fill would stand sealed as a shell inside
  if (aSolids != 1 || aShells != 1 || !BRepCheck_Analyzer(aShape).IsValid())
  {
    return false;
  }
  // the history: each face of the body through the fuse and the merge; the spine generates the
  // faces made of the cylinder of the fill
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aResult;
  TopExp::MapShapes(aShape, TopAbs_FACE, aResult);
  occ::handle<BRepTools_History> aMerged = new BRepTools_History(*aFaces.History());
  aMerged->Merge(aJoin.History());
  const auto imagesOf = [&](const TopoDS_Shape& theOf) {
    NCollection_List<TopoDS_Shape> aFused, anImages;
    if (!aFuse.IsDeleted(theOf))
    {
      aFused = aFuse.Modified(theOf);
      if (aFused.IsEmpty())
      {
        aFused.Append(theOf);
      }
    }
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeen;
    for (NCollection_List<TopoDS_Shape>::Iterator aM(aFused); aM.More(); aM.Next())
    {
      NCollection_List<TopoDS_Shape> aFinal;
      if (!aMerged->IsRemoved(aM.Value()))
      {
        aFinal = aMerged->Modified(aM.Value());
        if (aFinal.IsEmpty())
        {
          aFinal.Append(aM.Value());
        }
      }
      for (NCollection_List<TopoDS_Shape>::Iterator aF2(aFinal); aF2.More(); aF2.Next())
      {
        if (aResult.Contains(aF2.Value()) && aSeen.Add(aF2.Value()))
        {
          anImages.Append(aF2.Value());
        }
      }
    }
    return anImages;
  };
  NCollection_List<TopoDS_Shape> aRound;
  for (TopExp_Explorer anExp(aFill.Shape(), TopAbs_FACE); anExp.More(); anExp.Next())
  {
    if (BRepAdaptor_Surface(TopoDS::Face(anExp.Current()), false).GetType() == GeomAbs_Cylinder)
    {
      const NCollection_List<TopoDS_Shape> anImages = imagesOf(anExp.Current());
      for (NCollection_List<TopoDS_Shape>::Iterator anI(anImages); anI.More(); anI.Next())
      {
        aRound.Append(anI.Value());
      }
    }
  }
  if (aRound.IsEmpty())
  {
    return false;
  }
  theLaid.Lay(aShape);
  for (TopExp_Explorer anExp(theBody, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    if (!theLaid.IsBound(anExp.Current()))
    {
      theLaid.Bind(anExp.Current(), imagesOf(anExp.Current()));
    }
  }
  theLaid.Bind(theSpine, aRound);
  return true;
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::ComposeAcrossTheCrossing()
{
  // refused as stripes crossing: past R0 the walk names the back and the right of a bevelled
  // corner, just past it the back and the bevel, whose stripe there has a line of negative length
  if (NbFaultyContours() == 0 || NbContours() != 3)
  {
    return false;
  }
  for (int I = 1; I <= NbFaultyContours(); ++I)
  {
    if (StripeStatus(FaultyContour(I)) != ChFiDS_StripesCross)
    {
      return false;
    }
  }
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anE2F, aV2E;
  TopExp::MapShapesAndAncestors(myBody, TopAbs_EDGE, TopAbs_FACE, anE2F);
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anAsked;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aVertices[4];
  // every contour at one radius, every edge a line between two planes meeting convex: then each
  // build is the body cut by the rounded half-spaces of its edges, and so is their common
  for (int IC = 1; IC <= NbContours(); ++IC)
  {
    if (!IsConstant(IC))
    {
      return false;
    }
    for (int J = 1; J <= NbEdges(IC); ++J)
    {
      const TopoDS_Edge& anEdge = Edge(IC, J);
      anAsked.Add(anEdge);
      if (BRepAdaptor_Curve(anEdge).GetType() != GeomAbs_Line || !anE2F.Contains(anEdge)
          || anE2F.FindFromKey(anEdge).Extent() != 2)
      {
        return false;
      }
      const TopoDS_Face aF1 = TopoDS::Face(anE2F.FindFromKey(anEdge).First());
      const TopoDS_Face aF2 = TopoDS::Face(anE2F.FindFromKey(anEdge).Last());
      if (BRepAdaptor_Surface(aF1).GetType() != GeomAbs_Plane
          || BRepAdaptor_Surface(aF2).GetType() != GeomAbs_Plane
          || ChFi3d::DefineConnectType(anEdge, aF1, aF2, Precision::Confusion(), false)
               != ChFiDS_Convex)
      {
        return false;
      }
      for (TopExp_Explorer aV(anEdge, TopAbs_VERTEX); aV.More(); aV.Next())
      {
        aVertices[IC].Add(aV.Current());
      }
    }
  }
  const auto touch = [&](const int theA, const int theB) {
    for (int i = 1; i <= aVertices[theA].Extent(); ++i)
    {
      if (aVertices[theB].Contains(aVertices[theA](i)))
      {
        return true;
      }
    }
    return false;
  };
  // the corner: two contours apart, the third (the short one) touching both, and the two not
  // parallel - two parallel roundings crossing on a face eaten between them meet in a ridge
  // (ComposeAcrossTheRidges)
  int aFirst = 0, aSecond = 0;
  for (int A = 1; A <= 3 && aFirst == 0; ++A)
  {
    const int B = A % 3 + 1, C = 6 - A - B;
    if (!touch(A, B) && touch(A, C) && touch(B, C))
    {
      aFirst  = A;
      aSecond = B;
    }
  }
  if (aFirst == 0 || NbEdges(aFirst) != 1 || NbEdges(aSecond) != 1
      || BRepAdaptor_Curve(Edge(aFirst, 1))
           .Line()
           .Direction()
           .IsParallel(BRepAdaptor_Curve(Edge(aSecond, 1)).Line().Direction(),
                       Precision::Angular()))
  {
    return false;
  }
  // no corner of three roundings: their ball is no common of rounded half-spaces
  TopExp::MapShapesAndUniqueAncestors(myBody, TopAbs_VERTEX, TopAbs_EDGE, aV2E);
  for (int i = 1; i <= aV2E.Extent(); ++i)
  {
    int anAskedAt = 0;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aV2E(i)); anIt.More(); anIt.Next())
    {
      anAskedAt += anAsked.Contains(anIt.Value()) ? 1 : 0;
    }
    if (anAskedAt > 2)
    {
      return false;
    }
  }
  // the fillet without each of the two, built as asked
  BRepFilletAPI_MakeFillet aWithout1(myBody, GetFilletShape()), aWithout2(myBody, GetFilletShape());
  for (BRepFilletAPI_MakeFillet* aPart : {&aWithout1, &aWithout2})
  {
    const int aLeft = aPart == &aWithout1 ? aFirst : aSecond;
    aPart->myLaysOtherwise = LaysOtherwise::No;
    NCollection_Map<int> aLeftOut;
    aLeftOut.Add(aLeft);
    CopyInto(*aPart, aLeftOut, NCollection_Map<int>());
    aPart->Build();
    if (!aPart->IsDone())
    {
      return false;
    }
  }
  return LayJoined({&aWithout1, &aWithout2}, BOPAlgo_COMMON, Message_ProgressRange());
}

//=================================================================================================

//! What theMaker made of theShape, itself where it was left as it is, added to theOut.
static void AddOnward(BRepBuilderAPI_MakeShape&       theMaker,
                      const TopoDS_Shape&             theShape,
                      NCollection_List<TopoDS_Shape>& theOut)
{
  if (theMaker.IsDeleted(theShape))
  {
    return;
  }
  const NCollection_List<TopoDS_Shape>& aModified = theMaker.Modified(theShape);
  if (aModified.IsEmpty())
  {
    theOut.Append(theShape);
  }
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(aModified); anIt.More(); anIt.Next())
  {
    theOut.Append(anIt.Value());
  }
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::LayJoined(const std::vector<BRepFilletAPI_MakeFillet*>& theParts,
                                         const BOPAlgo_Operation                       theHow,
                                         const Message_ProgressRange&                  theRange)
{
  NCollection_List<TopoDS_Shape> anArguments, aTools;
  for (BRepFilletAPI_MakeFillet* aPart : theParts)
  {
    (anArguments.IsEmpty() ? anArguments : aTools).Append(aPart->Shape());
  }
  BRepAlgoAPI_BooleanOperation aJoin;
  aJoin.SetArguments(anArguments);
  aJoin.SetTools(aTools);
  aJoin.SetOperation(theHow);
  aJoin.Build(theRange);
  if (theRange.UserBreak())
  {
    myStoppedLaying = true;
    return false;
  }
  if (!aJoin.IsDone() || aJoin.HasErrors())
  {
    return false;
  }
  // the faces joined of each shape of the body, and the shapes each of those faces came of: a piece
  // two parts laid over one another came of what each made it of
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aSources;
  NCollection_DataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
                                                                                   aJoinedOf;
  NCollection_DataMap<TopoDS_Shape, NCollection_Map<int>, TopTools_ShapeMapHasher> aCameOf;
  for (const TopAbs_ShapeEnum aKind : {TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
  {
    TopExp::MapShapes(myBody, aKind, aSources);
  }
  for (int i = 1; i <= aSources.Extent(); ++i)
  {
    const TopoDS_Shape&            aSource = aSources(i);
    NCollection_List<TopoDS_Shape> aJoined;
    for (BRepFilletAPI_MakeFillet* aPart : theParts)
    {
      NCollection_List<TopoDS_Shape> aMade;
      if (aSource.ShapeType() == TopAbs_FACE)
      {
        AddOnward(*aPart, aSource, aMade);
      }
      else
      {
        aMade = aPart->Generated(aSource);
      }
      for (NCollection_List<TopoDS_Shape>::Iterator aM(aMade); aM.More(); aM.Next())
      {
        AddOnward(aJoin, aM.Value(), aJoined);
      }
    }
    for (NCollection_List<TopoDS_Shape>::Iterator aJ(aJoined); aJ.More(); aJ.Next())
    {
      if (!aCameOf.IsBound(aJ.Value()))
      {
        aCameOf.Bind(aJ.Value(), NCollection_Map<int>());
      }
      aCameOf.ChangeFind(aJ.Value()).Add(i);
    }
    aJoinedOf.Bind(aSource, aJoined);
  }
  // THE PIECES OF ONE FACE ARE MERGED, TWO FACES STAY TWO: the join cuts a face where the parts
  // laid it otherwise, and only those cuts are taken out. Two faces of one plane the body kept
  // apart stay so, with the edge between them, as the walk leaves them. Two that the parts laid
  // over one another, as the fills between two ribs lay the ends of both, are one
  ShapeUpgrade_UnifySameDomain anUnify(aJoin.Shape(), true, true, true);
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anE2F;
  TopExp::MapShapesAndUniqueAncestors(aJoin.Shape(), TopAbs_EDGE, TopAbs_FACE, anE2F);
  for (int i = 1; i <= anE2F.Extent(); ++i)
  {
    if (anE2F(i).Extent() != 2)
    {
      continue;
    }
    const NCollection_Map<int>* aFirst  = aCameOf.Seek(anE2F(i).First());
    const NCollection_Map<int>* aSecond = aCameOf.Seek(anE2F(i).Last());
    if (aFirst != nullptr && aSecond != nullptr && !aFirst->HasIntersection(*aSecond))
    {
      anUnify.KeepShape(anE2F.FindKey(i));
    }
  }
  // a vertex of the body every part left standing is no cut of the join
  std::vector<NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>> aStanding(
    theParts.size());
  for (size_t aPart = 0; aPart < theParts.size(); ++aPart)
  {
    TopExp::MapShapes(theParts[aPart]->Shape(), TopAbs_VERTEX, aStanding[aPart]);
  }
  for (int i = 1; i <= aSources.Extent(); ++i)
  {
    const TopoDS_Shape& aVertex = aSources(i);
    if (aVertex.ShapeType() != TopAbs_VERTEX
        || !std::all_of(aStanding.begin(), aStanding.end(), [&aVertex](const auto& theOfPart) {
             return theOfPart.Contains(aVertex);
           }))
    {
      continue;
    }
    NCollection_List<TopoDS_Shape> aJoined;
    AddOnward(aJoin, aVertex, aJoined);
    for (NCollection_List<TopoDS_Shape>::Iterator aJ(aJoined); aJ.More(); aJ.Next())
    {
      anUnify.KeepShape(aJ.Value());
    }
  }
  anUnify.Build();
  const TopoDS_Shape& aShape   = anUnify.Shape();
  const auto          nbSolids = [](const TopoDS_Shape& theShape) {
    int aNb = 0;
    for (TopExp_Explorer anExp(theShape, TopAbs_SOLID); anExp.More(); anExp.Next())
    {
      ++aNb;
    }
    return aNb;
  };
  if (nbSolids(aShape) != nbSolids(myBody) || !BRepCheck_Analyzer(aShape).IsValid())
  {
    return false;
  }
  // the history: what each part made of a shape of the body, through the join and the merge
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aResult;
  TopExp::MapShapes(aShape, TopAbs_FACE, aResult);
  const occ::handle<BRepTools_History> aMerged = anUnify.History();
  myLaid.Lay(aShape);
  for (int i = 1; i <= aSources.Extent(); ++i)
  {
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeen;
    NCollection_List<TopoDS_Shape>                         anImages;
    for (NCollection_List<TopoDS_Shape>::Iterator aJ(aJoinedOf.Find(aSources(i))); aJ.More();
         aJ.Next())
    {
      NCollection_List<TopoDS_Shape> aFinal;
      if (!aMerged->IsRemoved(aJ.Value()))
      {
        aFinal = aMerged->Modified(aJ.Value());
        if (aFinal.IsEmpty())
        {
          aFinal.Append(aJ.Value());
        }
      }
      for (NCollection_List<TopoDS_Shape>::Iterator aF(aFinal); aF.More(); aF.Next())
      {
        if (aResult.Contains(aF.Value()) && aSeen.Add(aF.Value()))
        {
          anImages.Append(aF.Value());
        }
      }
    }
    myLaid.Bind(aSources(i), anImages);
  }
  return true;
}

//=================================================================================================

//! THE TOLERANCES OF THE EDGES AND THE VERTICES A FILLET MADE, TAKEN DOWN TO WHAT THEY HOLD: the
//! walk gives its lines of contact the tolerance it walks with, 1e-4, where they stand 1e-7 off
//! their faces, and two roundings meeting in a low ridge stand closer than that beside it. Joined
//! as they were built, the roundings R2 in a gap of 3.98 to 3.995 came back as one of the two, or
//! as no body; taken down, every gap from 3 to 3.99999 joins within 1e-6 of the section under the
//! ridge. The edges and the vertices of theBody are left: they are its own.
static void TightenTheNew(const TopoDS_Shape& theShape, const TopoDS_Shape& theBody)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anOwn;
  TopExp::MapShapes(theBody, anOwn);
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anE2F;
  TopExp::MapShapesAndAncestors(theShape, TopAbs_EDGE, TopAbs_FACE, anE2F);
  // the walk leaves a curve at places between those it is measured at a little further off than at
  // them
  constexpr double   THE_MARGIN = 2.0;
  ShapeAnalysis_Edge aCheck;
  // what each vertex has to hold: the ends of its edges, each with the tolerance of the edge. An
  // edge of the body ends at vertices of the body
  NCollection_IndexedDataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher> aNeeds;
  for (int i = 1; i <= anE2F.Extent(); ++i)
  {
    if (anOwn.Contains(anE2F.FindKey(i)))
    {
      continue;
    }
    const TopoDS_Edge anEdge = TopoDS::Edge(anE2F.FindKey(i).Oriented(TopAbs_FORWARD));
    bool   isMeasured        = !BRep_Tool::Degenerated(anEdge) && BRep_Tool::SameParameter(anEdge);
    double aHolds            = Precision::Confusion();
    for (NCollection_List<TopoDS_Shape>::Iterator aF(anE2F(i)); aF.More() && isMeasured; aF.Next())
    {
      const TopoDS_Face& aFace = TopoDS::Face(aF.Value());
      double             anOff = 0.0;
      aCheck.CheckSameParameter(anEdge, aFace, anOff);
      isMeasured = !aCheck.Status(ShapeExtend_FAIL);
      aHolds     = std::max({aHolds, THE_MARGIN * anOff, BRep_Tool::Tolerance(aFace)});
    }
    if (isMeasured && aHolds < BRep_Tool::Tolerance(anEdge))
    {
      occ::down_cast<BRep_TEdge>(anEdge.TShape())->Tolerance(aHolds);
    }
    double                        aFirst = 0.0, aLast = 0.0;
    const occ::handle<Geom_Curve> aCurve = BRep_Tool::Curve(anEdge, aFirst, aLast);
    TopoDS_Vertex                 anEnds[2];
    TopExp::Vertices(anEdge, anEnds[0], anEnds[1]);
    for (const int anEnd : {0, 1})
    {
      const TopoDS_Vertex& aVertex = anEnds[anEnd];
      if (aVertex.IsNull())
      {
        continue;
      }
      // the vertex of an edge that cannot be measured keeps its tolerance
      const double aNeed =
        isMeasured
          ? BRep_Tool::Tolerance(anEdge)
              + BRep_Tool::Pnt(aVertex).Distance(aCurve->Value(anEnd == 0 ? aFirst : aLast))
          : BRep_Tool::Tolerance(aVertex);
      if (double* aHad = aNeeds.ChangeSeek(aVertex))
      {
        *aHad = std::max(*aHad, aNeed);
      }
      else
      {
        aNeeds.Add(aVertex, aNeed);
      }
    }
  }
  for (int i = 1; i <= aNeeds.Extent(); ++i)
  {
    const TopoDS_Vertex& aVertex = TopoDS::Vertex(aNeeds.FindKey(i));
    if (!anOwn.Contains(aVertex) && aNeeds(i) < BRep_Tool::Tolerance(aVertex))
    {
      occ::down_cast<BRep_TVertex>(aVertex.TShape())->Tolerance(aNeeds(i));
    }
  }
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::ComposeAcrossTheRidges(const Message_ProgressRange& theRange)
{
  const std::vector<ChFi3d_RidgePair>& aRidges = myBuilder.RidgePairs();
  const int                            aNb     = NbContours();
  if (aRidges.empty())
  {
    return false;
  }
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anE2F;
  TopExp::MapShapesAndAncestors(myBody, TopAbs_EDGE, TopAbs_FACE, anE2F);
  // the contours meeting at a vertex, one after another, are one part: aPartOf leads each to the
  // first of its part
  std::vector<int> aPartOf(aNb + 1);
  for (int IC = 0; IC <= aNb; ++IC)
  {
    aPartOf[IC] = IC;
  }
  const auto aHead = [&aPartOf](int theIC) {
    while (aPartOf[theIC] != theIC)
    {
      theIC = aPartOf[theIC];
    }
    return theIC;
  };
  NCollection_DataMap<TopoDS_Shape, int, TopTools_ShapeMapHasher> aFirstAt;
  int                                                             aConcave = 0, aConvex = 0;
  for (int IC = 1; IC <= aNb; ++IC)
  {
    if (!IsConstant(IC))
    {
      return false;
    }
    for (int J = 1; J <= NbEdges(IC); ++J)
    {
      const TopoDS_Edge& anEdge = Edge(IC, J);
      if (!anE2F.Contains(anEdge) || anE2F.FindFromKey(anEdge).Extent() != 2)
      {
        return false;
      }
      const ChFiDS_TypeOfConcavity aKind =
        ChFi3d::DefineConnectType(anEdge,
                                  TopoDS::Face(anE2F.FindFromKey(anEdge).First()),
                                  TopoDS::Face(anE2F.FindFromKey(anEdge).Last()),
                                  Precision::Confusion(),
                                  false);
      // an edge concave along a part of it and convex along the rest adds material and takes it
      // away: neither a union nor a common of the parts is the fillet of it
      if (aKind != ChFiDS_Concave && aKind != ChFiDS_Convex)
      {
        return false;
      }
      aConcave += aKind == ChFiDS_Concave ? 1 : 0;
      aConvex += aKind == ChFiDS_Convex ? 1 : 0;
      for (TopExp_Explorer aV(anEdge, TopAbs_VERTEX); aV.More(); aV.Next())
      {
        if (const int* aFirst = aFirstAt.Seek(aV.Current()))
        {
          const int aOne = aHead(*aFirst), anOther = aHead(IC);
          aPartOf[std::max(aOne, anOther)] = std::min(aOne, anOther);
        }
        else
        {
          aFirstAt.Bind(aV.Current(), IC);
        }
      }
    }
  }
  if ((aConcave > 0) == (aConvex > 0))
  {
    return false;
  }
  // each part takes the first round no part it shares a ridge with is in
  std::vector<int> aRoundOf(aNb + 1, -1);
  int              aRounds = 0;
  for (int IC = 1; IC <= aNb; ++IC)
  {
    if (aHead(IC) != IC)
    {
      continue;
    }
    std::vector<bool> isTaken(aRounds + 1, false);
    for (const ChFi3d_RidgePair& aRidge : aRidges)
    {
      if (aRidge.First < 1 || aRidge.First > aNb || aRidge.Second < 1 || aRidge.Second > aNb)
      {
        return false;
      }
      const int aOne = aHead(aRidge.First), anOther = aHead(aRidge.Second);
      if (aOne == anOther)
      {
        return false;
      }
      const int aBeyond = aOne == IC ? anOther : (anOther == IC ? aOne : 0);
      if (aBeyond > 0 && aRoundOf[aBeyond] >= 0)
      {
        isTaken[aRoundOf[aBeyond]] = true;
      }
    }
    int aRound = 0;
    while (isTaken[aRound])
    {
      ++aRound;
    }
    aRoundOf[IC] = aRound;
    aRounds      = std::max(aRounds, aRound + 1);
  }
  // the common of an argument with several tools is that with their union, not of them all
  if (aConvex > 0 && aRounds > 2)
  {
    return false;
  }
  std::vector<std::unique_ptr<BRepFilletAPI_MakeFillet>> aParts;
  std::vector<BRepFilletAPI_MakeFillet*>                 aBuilt;
  Message_ProgressScope                                  aWork(theRange, "Ridges", aRounds + 1);
  for (int aRound = 0; aRound < aRounds; ++aRound)
  {
    NCollection_Map<int> aLeft;
    for (int IC = 1; IC <= aNb; ++IC)
    {
      if (aRoundOf[aHead(IC)] != aRound)
      {
        aLeft.Add(IC);
      }
    }
    aParts.push_back(std::make_unique<BRepFilletAPI_MakeFillet>(myBody, GetFilletShape()));
    BRepFilletAPI_MakeFillet& aPart = *aParts.back();
    aPart.myLaysOtherwise           = LaysOtherwise::No;
    CopyInto(aPart, aLeft, NCollection_Map<int>());
    aPart.Build(aWork.Next());
    if (aPart.IsStopped() || !aWork.More())
    {
      myStoppedLaying = true;
      return false;
    }
    if (!aPart.IsDone())
    {
      return false;
    }
    TightenTheNew(aPart.Shape(), myBody);
    aBuilt.push_back(&aPart);
  }
  // a join that lost a rounding whole, or both the faces a rounding is tangent to, is no fillet of
  // them all: the four upright edges of a cube of 4 rounded R2.5 leave nothing of its four sides,
  // and the common of the four, 42.81 of 64 mm^3, is four roundings meeting in ridges, each tangent
  // to nothing
  bool isLaid = LayJoined(aBuilt, aConcave > 0 ? BOPAlgo_FUSE : BOPAlgo_COMMON, aWork.Next());
  for (int IC = 1; IC <= aNb && isLaid; ++IC)
  {
    bool isKept = false;
    for (int J = 1; J <= NbEdges(IC) && !isKept; ++J)
    {
      isKept = myLaid.IsBound(Edge(IC, J)) && !myLaid.Images(Edge(IC, J)).IsEmpty();
    }
    bool isBorne = false;
    for (int J = 1; J <= NbEdges(IC) && !isBorne; ++J)
    {
      for (const TopoDS_Shape& aSide : anE2F.FindFromKey(Edge(IC, J)))
      {
        isBorne = isBorne || !myLaid.Images(aSide).IsEmpty();
      }
    }
    isLaid = isKept && isBorne;
  }
  if (!isLaid)
  {
    myLaid.Clear();
  }
  return isLaid;
}

//=================================================================================================

//! The lip laid (BRepFilletAPI_LipKeptOnItsEdge::Lay); a fault of the kernel on the way is no lay,
//! and the walk runs as before, which built these bodies before the lay was laid ahead of it.
static bool LaidAsALip(const TopoDS_Shape&      theBody,
                       const TopoDS_Edge&       theSpine,
                       const double             theR,
                       BRepFilletAPI_LaidShape& theLaid)
{
  return LaidOrNothing(theLaid, [&] {
    return BRepFilletAPI_LipKeptOnItsEdge::Lay(theBody, theSpine, theR, theLaid);
  });
}

//! Whether a contour of theBuilder is a fillet of two legs: the ways of laying a rounding other
//! than the walk (a lip laid exactly, a contour built again in parts) know one radius, and lose the
//! second leg.
static bool HasTwoLegs(const ChFi3d_FilBuilder& theBuilder)
{
  for (int IC = 1; IC <= theBuilder.NbElements(); ++IC)
  {
    const occ::handle<ChFiDS_FilSpine> aSpine =
      occ::down_cast<ChFiDS_FilSpine>(theBuilder.Value(IC));
    if (!aSpine.IsNull() && aSpine->SecondLeg() > 0.0)
    {
      return true;
    }
  }
  return false;
}

void BRepFilletAPI_MakeFillet::Build(const Message_ProgressRange& theRange)
{
  // a fillet of two legs is walked, and laid no other way
  const LaysOtherwise aLaysOtherwise = myLaysOtherwise;
  if (HasTwoLegs(myBuilder))
  {
    myLaysOtherwise = LaysOtherwise::No;
  }

  // the switch is given back however the build ends, an exception of the kernel included
  struct Restore
  {
    LaysOtherwise& Switch;
    LaysOtherwise  Was;

    ~Restore() { Switch = Was; }
  } aRestore{myLaysOtherwise, aLaysOtherwise};

  BuildLaid(theRange);
}

void BRepFilletAPI_MakeFillet::BuildLaid(const Message_ProgressRange& theRange)
{
  myLaid.Clear();
  myLaidOnSurface.Clear();
  myStoppedLaying = false;
  // A ROUNDING KEPT ON ITS EDGE PAST THE STEP OF A LIP rolls on along the lip's edge: the walk
  // keeps it on the surface of the lip's top past its edge (1831.936873 for a lip 2 wide at R3,
  // the volume kept on the surface) where the union of the balls rolled on the edge is 1835.2188;
  // laid directly, before the walk, where the lip is recognised exactly
  if (myLaysOtherwise == LaysOtherwise::Yes && myBuilder.CornerSetback() <= 0.0 && NbContours() == 1
      && NbEdges(1) == 1 && IsConstant(1)
      && myBuilder.OverflowOf(myBuilder.Value(1)) == ChFi3d_KeepEdge
      && LaidAsALip(myBody, Edge(1, 1), Radius(1), myLaid))
  {
    TakeTheLaid();
    return;
  }
  // the walk, and the build kept on the surface where it is refused rolled on the edge
  Message_ProgressScope aWork(theRange, "Fillet", 5);
  myBuilder.Compute(aWork.Next());
  // done with no face made, or with a contour left standing, is not done (BRepFilletAPI_MadeAFace,
  // BRepFilletAPI_TookEveryContour)
  const bool isDone = myBuilder.IsDone() && BRepFilletAPI_MadeAFace(myBuilder, myBody)
                      && BRepFilletAPI_TookEveryContour(myBuilder);
  // A CONTOUR REFUSED WHERE A SIDE WALKED ON ITS FACE EXTENDED PAST A WALL IT RAN OFF ONTO: built
  // again ended as the walk ends it. The 22 edges of the blades of a fan into its hub, rounded R1,
  // the side on a blade running off it onto the blade's top while the side on the hub goes on over
  // a tangent edge: walked on, 10 of 20 contours are refused (WalkingFailure); ended as the walk
  // ends them, all build sound (13375.2064 mm^3; the walk of OCCT 8.0.1 13375.0467). An edge
  // between the rounded feet of two bosses builds walked on and is not built again
  if (!isDone && !IsStopped() && myLaysOtherwise == LaysOtherwise::Yes
      && WalkAsItEndsWhereRunningOffFails(aWork.Next()))
  {
    TakeTheLaid();
    return;
  }
  // EVERY EDGE OF A BOX AT HALF ITS LEAST SIDE, refused by the walk where a face is eaten to a
  // point, is the box swept by a ball, laid directly
  // laid otherwise only in a build its caller asked for, not in a part of a composition, and with
  // no corner set back
  if (!isDone && !IsStopped() && myLaysOtherwise == LaysOtherwise::Yes
      && myBuilder.CornerSetback() <= 0.0)
  {
    const double aRadius = OneRadiusOnEveryEdge();
    // TWO CONTOURS APART MEETING PAST THE SHORT STRIPE BETWEEN THEM (the top edges of a block of 10
    // whose upright edge is bevelled 0.5, rounded R2: each mitre with the bevel's rounding is laid
    // on its own and the first cuts that stripe past its other end) are the common of the fillet
    // without each of them: 982.481443909 against the rule of the three rounded half-spaces
    // 982.481444021
    // A CONCAVE EDGE KEPT ON ITS SURFACE WHOSE FACE BEYOND GROWS (or past both its faces): the
    // fill laid directly
    // a fault of the kernel in the parts or in their join leaves the refusal of the walk standing
    const auto isComposed = [this](const Message_ProgressRange& theOfRidges) {
      return LaidOrNothing(myLaid, [&] { return ComposeAcrossTheRidges(theOfRidges); });
    };
    // ROUNDINGS MEETING IN A RIDGE WHOSE ENDS NO ONE FACE CLOSES are built apart and joined: two
    // ribs 10 long on a plate of 20, 3 apart, their feet R2 each, add 16.957816 mm^3 - the section
    // under the ridge times the length
    const bool isConcaveFill = NbContours() == 1 && NbEdges(1) == 1 && IsConstant(1)
                               && myBuilder.OverflowOf(myBuilder.Value(1)) == ChFi3d_KeepSurface
                               && LayConcaveFillPastItsFaces(myBody, Edge(1, 1), Radius(1), myLaid);
    if (isConcaveFill
        || (aRadius > 0.0
            && BRepFilletAPI_RoundedBox::Lay(myBody, aRadius, Precision::Confusion(), myLaid))
        || ComposeAcrossTheCrossing() || isComposed(aWork.Next()))
    {
      TakeTheLaid();
      return;
    }
  }
  // the edges at the ends cut in two are joined before the rounding is taken off its edge
  const WalkCame aCame = isDone ? WalkCame::Done : WalkCame::Refused;
  if (!IsStopped() && myLaysOtherwise == LaysOtherwise::Yes
      && LaidOrNothing(myLaid, [&] { return LayWithCutEdgesJoined(aCame, aWork.Next()); }))
  {
    TakeTheLaid();
    return;
  }
  if (!isDone && !IsStopped() && myLaysOtherwise == LaysOtherwise::Yes
      && LayOnSurfaceWhereTheEdgeCannot(aWork.Next()))
  {
    TakeTheLaid();
    return;
  }
  if (isDone)
  {
    Done();
    myShape = myBuilder.Shape();
    if (myLaysOtherwise == LaysOtherwise::Yes)
    {
      JoinTwinPieces();
      LayG2Corners();
    }

    // creation of the Map.
    TopExp_Explorer ex;
    for (ex.Init(myShape, TopAbs_FACE); ex.More(); ex.Next())
    {
      myMap.Add(ex.Current());
    }
  }
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::LayOnSurfaceWhereTheEdgeCannot(const Message_ProgressRange& theRange)
{
  // every contour is built again, at its one radius
  for (int anIC = 1; anIC <= NbContours(); ++anIC)
  {
    if (!IsConstant(anIC))
    {
      return false;
    }
  }
  // the contours refused (all where only a vertex is) of a constant radius rolled on the edge
  NCollection_Map<int> anAsked;
  for (int k = 1; k <= myBuilder.NbFaultyContours(); ++k)
  {
    anAsked.Add(myBuilder.FaultyContour(k));
  }
  if (anAsked.IsEmpty())
  {
    for (int anIC = 1; anIC <= NbContours(); ++anIC)
    {
      anAsked.Add(anIC);
    }
  }
  NCollection_Map<int> anOnSurface;
  for (NCollection_Map<int>::Iterator anIt(anAsked); anIt.More(); anIt.Next())
  {
    const int anIC = anIt.Key();
    if (anIC >= 1 && anIC <= NbContours()
        && myBuilder.OverflowOf(myBuilder.Value(anIC)) == ChFi3d_KeepEdge)
    {
      anOnSurface.Add(anIC);
    }
  }
  if (anOnSurface.IsEmpty())
  {
    return false;
  }
  // built afresh: a builder computed once and refused does not compute the same contours again
  // to the same end (an edge R3 between the rounded feet of two bosses, feet R0.5: refused again
  // kept on its surface after it was refused rolled on its edge, built from the start)
  BRepFilletAPI_MakeFillet aPart(myBody, GetFilletShape());
  CopyInto(aPart, NCollection_Map<int>(), anOnSurface);
  if (!LayFrom(aPart, theRange, occ::handle<BRepTools_History>()))
  {
    return false;
  }
  for (NCollection_Map<int>::Iterator anIt(anOnSurface); anIt.More(); anIt.Next())
  {
    myLaidOnSurface.Add(anIt.Key());
  }
  return true;
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::TakeTheLaid()
{
  Done();
  myShape = myLaid.Shape();
  for (TopExp_Explorer ex(myShape, TopAbs_FACE); ex.More(); ex.Next())
  {
    myMap.Add(ex.Current());
  }
}

//=================================================================================================

//! The one shape theShape stands for in the body theOntoPart leads to: its image, or itself.
static TopoDS_Shape ImageOnto(const TopoDS_Shape&                   theShape,
                              const occ::handle<BRepTools_History>& theOntoPart)
{
  return theOntoPart.IsNull() || theOntoPart->Modified(theShape).IsEmpty()
           ? theShape
           : theOntoPart->Modified(theShape).First();
}

void BRepFilletAPI_MakeFillet::TakeLaid(BRepFilletAPI_MakeFillet&             thePart,
                                        const occ::handle<BRepTools_History>& theOntoPart)
{
  BRepFilletAPI_LaidShape aLaid;
  aLaid.Lay(thePart.Shape());
  for (TopExp_Explorer anExp(myBody, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const TopoDS_Shape             aFace    = ImageOnto(anExp.Current(), theOntoPart);
    NCollection_List<TopoDS_Shape> anImages = thePart.Modified(aFace);
    if (anImages.IsEmpty() && !thePart.IsDeleted(aFace))
    {
      anImages.Append(aFace);
    }
    aLaid.Bind(anExp.Current(), anImages);
  }
  for (const TopAbs_ShapeEnum aKind : {TopAbs_EDGE, TopAbs_VERTEX})
  {
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeen;
    for (TopExp_Explorer anExp(myBody, aKind); anExp.More(); anExp.Next())
    {
      if (!aSeen.Add(anExp.Current()))
      {
        continue;
      }
      const NCollection_List<TopoDS_Shape> aGenerated =
        thePart.Generated(ImageOnto(anExp.Current(), theOntoPart));
      if (!aGenerated.IsEmpty())
      {
        aLaid.Bind(anExp.Current(), aGenerated);
      }
    }
  }
  myLaid = aLaid;
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::WalkAsItEndsWhereRunningOffFails(
  const Message_ProgressRange& theRange)
{
  // only where a contour refused is one whose side ran off a wall: a refusal of another contour is
  // left to the ways after this one
  bool isRanOffRefused = false;
  for (int k = 1; k <= myBuilder.NbFaultyContours(); ++k)
  {
    const int anIC = myBuilder.FaultyContour(k);
    isRanOffRefused =
      isRanOffRefused
      || (anIC >= 1 && anIC <= NbContours() && myBuilder.RanOffAWall(myBuilder.Value(anIC)));
  }
  if (!isRanOffRefused)
  {
    return false;
  }
  // every contour is built again at its one radius (CopyInto)
  for (int anIC = 1; anIC <= NbContours(); ++anIC)
  {
    if (!IsConstant(anIC))
    {
      return false;
    }
  }
  // built afresh, every contour as asked, each side that runs off onto a wall ended as the walk
  // ends it
  BRepFilletAPI_MakeFillet aPart(myBody, GetFilletShape());
  CopyInto(aPart, NCollection_Map<int>(), NCollection_Map<int>());
  aPart.myBuilder.SetRunOff(ChFi3d_RunOff::AsTheWalkEnds);
  return LayFrom(aPart, theRange, occ::handle<BRepTools_History>());
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::LayFrom(BRepFilletAPI_MakeFillet&             thePart,
                                       const Message_ProgressRange&          theRange,
                                       const occ::handle<BRepTools_History>& theOntoPart)
{
  // the edges cut in two are joined by the build asked for alone, not once more in its parts
  thePart.myCutEdges = CutEdges::LeftAsTheyAre;
  thePart.Build(theRange);
  if (thePart.IsStopped())
  {
    myStoppedLaying = true;
  }
  if (!thePart.IsDone())
  {
    return false;
  }
  TakeLaid(thePart, theOntoPart);
  for (int anIC = 1; anIC <= NbContours(); ++anIC)
  {
    const TopoDS_Edge anEdge = TopoDS::Edge(ImageOnto(Edge(anIC, 1), theOntoPart));
    if (thePart.IsLaidOnSurface(thePart.Contour(anEdge)))
    {
      myLaidOnSurface.Add(anIC);
    }
  }
  return true;
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::LayWithCutEdgesJoined(const WalkCame               theWalk,
                                                     const Message_ProgressRange& theRange)
{
  if (myCutEdges == CutEdges::LeftAsTheyAre)
  {
    return false;
  }
  for (int anIC = 1; anIC <= NbContours(); ++anIC)
  {
    if (!IsConstant(anIC))
    {
      return false;
    }
  }
  // the vertices from each end of a contour on that hold two of its edges and no other: the ones an
  // edge can be cut in two at
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aV2E;
  TopExp::MapShapesAndUniqueAncestors(myBody, TopAbs_VERTEX, TopAbs_EDGE, aV2E);
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aCuts;
  for (int anIC = 1; anIC <= NbContours(); ++anIC)
  {
    const int aNb = NbEdges(anIC);
    if (Closed(anIC))
    {
      continue;
    }
    const auto addCuts = [&](const int theEnd, const int theStep) {
      for (int J = theEnd; J + theStep >= 1 && J + theStep <= aNb; J += theStep)
      {
        TopoDS_Vertex aShared;
        if (!TopExp::CommonVertex(Edge(anIC, J), Edge(anIC, J + theStep), aShared)
            || !aV2E.Contains(aShared) || aV2E.FindFromKey(aShared).Extent() != 2)
        {
          return;
        }
        aCuts.Add(aShared);
      }
    };
    addCuts(1, 1);
    addCuts(aNb, -1);
  }
  if (aCuts.IsEmpty())
  {
    return false;
  }
  if (theWalk == WalkCame::Done && BRepCheck_Analyzer(myBuilder.Shape()).IsValid())
  {
    return false;
  }
  // two edges of one line or circle are joined there, others are not; every other vertex of the
  // body is kept
  ShapeUpgrade_UnifySameDomain aJoin(myBody, true, false, false);
  for (int i = 1; i <= aV2E.Extent(); ++i)
  {
    if (!aCuts.Contains(aV2E.FindKey(i)))
    {
      aJoin.KeepShape(aV2E.FindKey(i));
    }
  }
  aJoin.Build();
  if (aJoin.Shape().IsNull() || !aJoin.History()->HasModified())
  {
    return false;
  }
  BRepFilletAPI_MakeFillet aPart(aJoin.Shape(), GetFilletShape());
  CopyInto(aPart, NCollection_Map<int>(), NCollection_Map<int>(), aJoin.History());
  if (aPart.NbContours() != NbContours() || !LayFrom(aPart, theRange, aJoin.History()))
  {
    return false;
  }
  if (!BRepCheck_Analyzer(myLaid.Shape()).IsValid())
  {
    myLaidOnSurface.Clear();
    return false;
  }
  return true;
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::CopyInto(BRepFilletAPI_MakeFillet&             thePart,
                                        const NCollection_Map<int>&           theLeft,
                                        const NCollection_Map<int>&           theOnSurface,
                                        const occ::handle<BRepTools_History>& theOntoPart)
{
  thePart.SetTangentPropagation(myBuilder.TangentPropagation());
  thePart.SetOverflow(myBuilder.Overflow());
  thePart.myBuilder.SetRunOff(myBuilder.RunOff());
  if (myBuilder.CornerSetback() > 0.0)
  {
    thePart.SetCornerSetback(myBuilder.CornerSetback());
  }
  if (myParams.has_value() && myParams->When == ParamsGiven::BeforeEdges)
  {
    thePart.SetParams(myParams->Tang,
                      myParams->Tesp,
                      myParams->T2d,
                      myParams->TApp3d,
                      myParams->TolApp2d,
                      myParams->Fleche);
  }
  if (myContinuity.has_value())
  {
    thePart.SetContinuity(myContinuity->Internal, myContinuity->AngleTol);
  }
  for (int IC = 1; IC <= NbContours(); ++IC)
  {
    if (theLeft.Contains(IC))
    {
      continue;
    }
    const ChFi3d_Overflow anOverflow =
      theOnSurface.Contains(IC) ? ChFi3d_KeepSurface : myBuilder.OverflowOf(myBuilder.Value(IC));
    for (int J = 1; J <= NbEdges(IC); ++J)
    {
      const TopoDS_Edge anEdge = TopoDS::Edge(ImageOnto(Edge(IC, J), theOntoPart));
      thePart.Add(Radius(IC), anEdge);
      thePart.SetOverflow(anEdge, anOverflow);
    }
    // the section of the contour, a conic or of curvature continuous, as asked
    const occ::handle<ChFiDS_FilSpine> aSpine =
      occ::down_cast<ChFiDS_FilSpine>(myBuilder.Value(IC));
    const int aPartIC = thePart.Contour(TopoDS::Edge(ImageOnto(Edge(IC, 1), theOntoPart)));
    if (!aSpine.IsNull() && aPartIC > 0)
    {
      thePart.SetSection(aSpine->Section(), aPartIC);
    }
  }
  if (myParams.has_value() && myParams->When == ParamsGiven::AfterEdges)
  {
    thePart.SetParams(myParams->Tang,
                      myParams->Tesp,
                      myParams->T2d,
                      myParams->TApp3d,
                      myParams->TolApp2d,
                      myParams->Fleche);
  }
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::IsLaidOnSurface(const int IC) const
{
  return myLaidOnSurface.Contains(IC);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::JoinTwinPieces()
{
  // the faces of the blends: those of the result no face of the body stands for (the piece a cut
  // puts after its surface datum is no image of the edge it rounds)
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aKept;
  for (TopExp_Explorer anExp(myBody, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const NCollection_List<TopoDS_Shape> anImages = Modified(anExp.Current());
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(anImages); anIt.More(); anIt.Next())
    {
      aKept.Add(anIt.Value());
    }
    aKept.Add(anExp.Current());
  }
  NCollection_List<TopoDS_Shape> aStripes;
  for (TopExp_Explorer anExp(myShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    if (!aKept.Contains(anExp.Current()))
    {
      aStripes.Append(anExp.Current());
    }
  }
  TopoDS_Shape                   aJoined;
  BRepFilletAPI_G2Corner::Images aSplits;
  if (aStripes.IsEmpty() || !BRepFilletAPI_TwinPieces::Join(myShape, aStripes, aJoined, aSplits))
  {
    return;
  }
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aResult;
  for (TopExp_Explorer anExp(myShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    aResult.Add(anExp.Current());
  }
  LayAgain(aJoined, aSplits, aResult);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::LayG2Corners()
{
  if (NbContours() == 0)
  {
    return;
  }
  // the faces of the stripes, those of sections continuous in curvature apart, and the faces of the
  // body as they stand in the result
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aStripes, aCurvatureStripes, aKept,
    aResult;
  for (TopExp_Explorer anExp(myShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    aResult.Add(anExp.Current());
  }
  for (int anIC = 1; anIC <= NbContours(); ++anIC)
  {
    const occ::handle<ChFiDS_FilSpine> aSpine =
      occ::down_cast<ChFiDS_FilSpine>(myBuilder.Value(anIC));
    const bool isG2 =
      !aSpine.IsNull() && aSpine->Section().Kind == BlendFunc_CurvatureContinuousSection;
    for (int anIE = 1; anIE <= NbEdges(anIC); ++anIE)
    {
      const NCollection_List<TopoDS_Shape> aGenerated = Generated(Edge(anIC, anIE));
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(aGenerated); anIt.More(); anIt.Next())
      {
        aStripes.Add(anIt.Value());
        if (isG2)
        {
          aCurvatureStripes.Add(anIt.Value());
        }
      }
    }
  }
  if (aCurvatureStripes.IsEmpty())
  {
    return;
  }
  for (TopExp_Explorer anExp(myBody, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const NCollection_List<TopoDS_Shape> anImages = Modified(anExp.Current());
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(anImages); anIt.More(); anIt.Next())
    {
      aKept.Add(anIt.Value());
    }
    aKept.Add(anExp.Current());
  }
  // a corner: a face of the result neither of a stripe nor of the body, curved, every stripe beside
  // it of a section continuous in curvature (a corner a circular or a conic rounding meets stays as
  // the walk laid it; the other corners are laid all the same)
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEF;
  TopExp::MapShapesAndAncestors(myShape, TopAbs_EDGE, TopAbs_FACE, anEF);
  NCollection_List<TopoDS_Shape> aCorners;
  for (TopExp_Explorer anExp(myShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const TopoDS_Face& aFace = TopoDS::Face(anExp.Current());
    if (aStripes.Contains(aFace) || aKept.Contains(aFace)
        || BRepAdaptor_Surface(aFace, false).GetType() == GeomAbs_Plane)
    {
      continue;
    }
    bool isOfCurvature = true;
    for (TopExp_Explorer anEdge(aFace, TopAbs_EDGE); anEdge.More() && isOfCurvature; anEdge.Next())
    {
      if (!anEF.Contains(anEdge.Current()))
      {
        continue;
      }
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(anEF.FindFromKey(anEdge.Current()));
           anIt.More();
           anIt.Next())
      {
        if (aStripes.Contains(anIt.Value()) && !aCurvatureStripes.Contains(anIt.Value()))
        {
          isOfCurvature = false;
        }
      }
    }
    if (isOfCurvature)
    {
      aCorners.Append(aFace);
    }
  }
  // each corner laid on its own on the shape as it stands, a corner refused left as the walk laid
  // it; aSplits takes a face of the walk's result to the faces it became over every lay (a corner
  // beside another is cut at their border by the first and laid from its image)
  TopoDS_Shape                   aLaidShape = myShape;
  BRepFilletAPI_G2Corner::Images aSplits;
  const auto                     aNowOf = [&aSplits](const TopoDS_Shape& theFace) {
    NCollection_List<TopoDS_Shape>        aNow;
    const NCollection_List<TopoDS_Shape>* aSplit = aSplits.Seek(theFace);
    if (aSplit == nullptr)
    {
      aNow.Append(theFace);
      return aNow;
    }
    return *aSplit;
  };
  bool isLaid = false;
  for (NCollection_List<TopoDS_Shape>::Iterator aCorner(aCorners); aCorner.More(); aCorner.Next())
  {
    const NCollection_List<TopoDS_Shape> aNow = aNowOf(aCorner.Value());
    if (aNow.Extent() != 1)
    {
      continue;
    }
    NCollection_List<TopoDS_Shape> anOne;
    anOne.Append(aNow.First());
    TopoDS_Shape                   aNext;
    BRepFilletAPI_G2Corner::Images aStep;
    if (!BRepFilletAPI_G2Corner::Lay(aLaidShape, anOne, aNext, aStep))
    {
      continue;
    }
    // the images so far carried through this lay, then the faces of the walk's result it replaced
    for (BRepFilletAPI_G2Corner::Images::Iterator anIt(aSplits); anIt.More(); anIt.Next())
    {
      NCollection_List<TopoDS_Shape> aThen;
      for (NCollection_List<TopoDS_Shape>::Iterator anImage(anIt.Value()); anImage.More();
           anImage.Next())
      {
        const NCollection_List<TopoDS_Shape>* aSplit = aStep.Seek(anImage.Value());
        if (aSplit == nullptr)
        {
          aThen.Append(anImage.Value());
          continue;
        }
        for (NCollection_List<TopoDS_Shape>::Iterator aS(*aSplit); aS.More(); aS.Next())
        {
          aThen.Append(aS.Value());
        }
      }
      aSplits.ChangeFind(anIt.Key()) = aThen;
    }
    for (BRepFilletAPI_G2Corner::Images::Iterator anIt(aStep); anIt.More(); anIt.Next())
    {
      if (aResult.Contains(anIt.Key()) && !aSplits.IsBound(anIt.Key()))
      {
        aSplits.Bind(anIt.Key(), anIt.Value());
      }
    }
    aLaidShape = aNext;
    isLaid     = true;
  }
  if (!isLaid)
  {
    return;
  }
  LayAgain(aLaidShape, aSplits, aResult);
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::LayAgain(
  const TopoDS_Shape&                                           theShape,
  const BRepFilletAPI_G2Corner::Images&                         theSplits,
  const NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theResult)
{
  // the history of the walk carried through the pieces: a face of the result replaced stands for
  // the faces it became, each once (two halves joined into one face are one image)
  const auto aThrough = [&theSplits](const NCollection_List<TopoDS_Shape>& theImages) {
    NCollection_List<TopoDS_Shape>                         aMapped;
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeen;
    const auto anAppend = [&](const TopoDS_Shape& theShape) {
      if (aSeen.Add(theShape))
      {
        aMapped.Append(theShape);
      }
    };
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theImages); anIt.More(); anIt.Next())
    {
      const NCollection_List<TopoDS_Shape>* aSplit = theSplits.Seek(anIt.Value());
      if (aSplit == nullptr)
      {
        anAppend(anIt.Value());
        continue;
      }
      for (NCollection_List<TopoDS_Shape>::Iterator anS(*aSplit); anS.More(); anS.Next())
      {
        anAppend(anS.Value());
      }
    }
    return aMapped;
  };
  BRepFilletAPI_LaidShape aLaid;
  aLaid.Lay(theShape);
  for (TopExp_Explorer anExp(myBody, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    // a face standing in the result as it was is its own image (the walk's IsDeleted reads the map
    // of the result's faces, filled after this)
    NCollection_List<TopoDS_Shape> anImages = Modified(anExp.Current());
    if (anImages.IsEmpty() && theResult.Contains(anExp.Current()))
    {
      anImages.Append(anExp.Current());
    }
    aLaid.Bind(anExp.Current(), aThrough(anImages));
  }
  for (const TopAbs_ShapeEnum aKind : {TopAbs_EDGE, TopAbs_VERTEX})
  {
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeen;
    for (TopExp_Explorer anExp(myBody, aKind); anExp.More(); anExp.Next())
    {
      if (!aSeen.Add(anExp.Current()))
      {
        continue;
      }
      const NCollection_List<TopoDS_Shape> aGenerated = Generated(anExp.Current());
      if (!aGenerated.IsEmpty())
      {
        aLaid.Bind(anExp.Current(), aThrough(aGenerated));
      }
    }
  }
  myLaid  = aLaid;
  myShape = theShape;
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::Reset()
{
  NotDone();
  myLaid.Clear();
  myLaidOnSurface.Clear();
  myStoppedLaying = false;
  myBuilder.Reset();
  myMap.Clear();
}

//=================================================================================================

int BRepFilletAPI_MakeFillet::NbSurfaces() const
{
  // a result laid otherwise holds no surface of the walk: laid before it, there is no data
  // structure to ask at all (the lip kept on its edge)
  if (myLaid.IsLaid() || myBuilder.Builder().IsNull()
      || myBuilder.Builder()->DataStructure().IsNull())
  {
    return 0;
  }
  return (myBuilder.Builder()->DataStructure())->NbSurfaces();
}

//=================================================================================================

const NCollection_List<TopoDS_Shape>& BRepFilletAPI_MakeFillet::NewFaces(const int I)
{
  // the faces as the result holds them: a flat face laid on its plane is given as laid
  myNewFaces.Clear();
  if (myLaid.IsLaid() || myBuilder.Builder().IsNull())
  {
    return myNewFaces;
  }
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(myBuilder.Builder()->NewFaces(I)); anIt.More();
       anIt.Next())
  {
    const TopoDS_Shape aLaid = myBuilder.AsLaid(anIt.Value());
    if (!aLaid.IsNull())
    {
      myNewFaces.Append(aLaid);
    }
  }
  return myNewFaces;
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::Simulate(const int IC)
{
  myBuilder.Simulate(IC);
}

//=================================================================================================

int BRepFilletAPI_MakeFillet::NbSurf(const int IC) const
{
  return myBuilder.NbSurf(IC);
}

//=================================================================================================

occ::handle<NCollection_HArray1<ChFiDS_CircSection>> BRepFilletAPI_MakeFillet::Sect(
  const int IC,
  const int IS) const
{
  return myBuilder.Sect(IC, IS);
}

//=================================================================================================

const NCollection_List<TopoDS_Shape>& BRepFilletAPI_MakeFillet::Generated(const TopoDS_Shape& EorV)
{
  if (myLaid.IsLaid())
  {
    myGenerated.Clear();
    return EorV.ShapeType() == TopAbs_FACE ? myGenerated : myLaid.Images(EorV);
  }
  return myBuilder.Generated(EorV);
}

//=================================================================================================

const NCollection_List<TopoDS_Shape>& BRepFilletAPI_MakeFillet::Modified(const TopoDS_Shape& F)
{
  myGenerated.Clear();
  if (myLaid.IsLaid())
  {
    // a face standing in the result as it was is not modified
    const NCollection_List<TopoDS_Shape>& anImages = myLaid.Images(F);
    const bool isAsItWas = anImages.Extent() == 1 && anImages.First().IsSame(F);
    return F.ShapeType() == TopAbs_FACE && !isAsItWas ? anImages : myGenerated;
  }
  // each split is the face laid again where its edges were substituted, and a face laid again
  // with an edge of a blend in place of its own and not split is its image: it keeps its place and
  // its surface
  for (const TopAbs_State aState : {TopAbs_OUT, TopAbs_IN, TopAbs_ON})
  {
    if (!myBuilder.Builder()->IsSplit(F, aState))
    {
      continue;
    }
    for (NCollection_List<TopoDS_Shape>::Iterator It(myBuilder.Builder()->Splits(F, aState));
         It.More();
         It.Next())
    {
      const TopoDS_Shape* aRebuilt = myBuilder.Builder()->RebuiltFace(It.Value());
      const TopoDS_Shape  aLaid = myBuilder.AsLaid(aRebuilt != nullptr ? *aRebuilt : It.Value());
      // a split taken out as a lens is no image
      if (!aLaid.IsNull())
      {
        myGenerated.Append(aLaid);
      }
    }
  }
  if (myGenerated.IsEmpty())
  {
    if (const TopoDS_Shape* aRebuilt = myBuilder.Builder()->RebuiltFace(F))
    {
      const TopoDS_Shape aLaid = myBuilder.AsLaid(*aRebuilt);
      if (!aLaid.IsNull())
      {
        myGenerated.Append(aLaid);
      }
    }
  }
  // a face the blend left as it was, laid again with the edge of a lens taken out in place of its
  // own, is its image
  if (myGenerated.IsEmpty() && F.ShapeType() == TopAbs_FACE)
  {
    const TopoDS_Shape aLaid = myBuilder.AsLaid(F);
    if (!aLaid.IsNull() && !aLaid.IsSame(F))
    {
      myGenerated.Append(aLaid);
    }
  }
  return myGenerated;
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::IsDeleted(const TopoDS_Shape& F)
{
  // a face is kept where the result holds it or an image of it: a face whose every split was taken
  // out as a lens is deleted, a face laid again with the edge of a lens is kept
  if (F.IsNull())
  {
    return true;
  }
  if (F.ShapeType() == TopAbs_FACE && !myMap.Contains(F))
  {
    // the list a caller holds from Modified stays as it was
    const NCollection_List<TopoDS_Shape> aHeld   = myGenerated;
    const bool                           isGone  = Modified(F).IsEmpty();
    myGenerated                                  = aHeld;
    return isGone;
  }
  if (myLaid.IsLaid())
  {
    return F.ShapeType() == TopAbs_FACE && myLaid.Images(F).IsEmpty();
  }
  return !(myMap.Contains(F) || myBuilder.Builder()->IsSplit(F, TopAbs_OUT)
           || myBuilder.Builder()->IsSplit(F, TopAbs_IN)
           || myBuilder.Builder()->IsSplit(F, TopAbs_ON)
           || myBuilder.Builder()->RebuiltFace(F) != nullptr);
}

//=================================================================================================

int BRepFilletAPI_MakeFillet::NbFaultyContours() const
{
  if (myLaid.IsLaid())
  {
    return 0;
  }
  return myBuilder.NbFaultyContours();
}

//=================================================================================================

int BRepFilletAPI_MakeFillet::FaultyContour(const int I) const
{
  return myBuilder.FaultyContour(I);
}

//=================================================================================================

int BRepFilletAPI_MakeFillet::NbComputedSurfaces(const int IC) const
{
  if (myLaid.IsLaid())
  {
    return 0;
  }
  return myBuilder.NbComputedSurfaces(IC);
}

//=================================================================================================

occ::handle<Geom_Surface> BRepFilletAPI_MakeFillet::ComputedSurface(const int IC,
                                                                    const int IS) const
{
  return myBuilder.ComputedSurface(IC, IS);
}

//=================================================================================================

int BRepFilletAPI_MakeFillet::NbFaultyVertices() const
{
  if (myLaid.IsLaid())
  {
    return 0;
  }
  return myBuilder.NbFaultyVertices();
}

//=================================================================================================

TopoDS_Vertex BRepFilletAPI_MakeFillet::FaultyVertex(const int IV) const
{
  return myBuilder.FaultyVertex(IV);
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::HasResult() const
{
  if (myLaid.IsLaid())
  {
    return false;
  }
  return myBuilder.HasResult();
}

//=================================================================================================

TopoDS_Shape BRepFilletAPI_MakeFillet::BadShape() const
{
  return myBuilder.BadShape();
}

//=================================================================================================

ChFiDS_ErrorStatus BRepFilletAPI_MakeFillet::StripeStatus(const int IC) const
{
  if (myLaid.IsLaid())
  {
    return ChFiDS_Ok;
  }
  return myBuilder.StripeStatus(IC);
}

//=================================================================================================

TCollection_AsciiString BRepFilletAPI_MakeFillet::FaultyVertexMessage(const int IV) const
{
  return myBuilder.FaultyVertexMessage(IV);
}

//=================================================================================================

TCollection_AsciiString BRepFilletAPI_MakeFillet::StripeMessage(const int IC) const
{
  if (myLaid.IsLaid())
  {
    return TCollection_AsciiString();
  }
  return myBuilder.StripeMessage(IC);
}
