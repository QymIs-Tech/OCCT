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

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepTools_History.hxx>
#include <ChFi3d.hxx>
#include <NCollection_IndexedDataMap.hxx>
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

#include <cmath>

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
  // parallel - two parallel roundings crossing on a face eaten between them meet in a ridge, which
  // no common of the parts is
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
    aPart->SetTangentPropagation(myBuilder.TangentPropagation());
    aPart->SetOverflow(myBuilder.Overflow());
    if (myParams.has_value() && myParams->When == ParamsGiven::BeforeEdges)
    {
      aPart->SetParams(myParams->Tang,
                       myParams->Tesp,
                       myParams->T2d,
                       myParams->TApp3d,
                       myParams->TolApp2d,
                       myParams->Fleche);
    }
    if (myContinuity.has_value())
    {
      aPart->SetContinuity(myContinuity->Internal, myContinuity->AngleTol);
    }
    for (int IC = 1; IC <= NbContours(); ++IC)
    {
      if (IC == aLeft)
      {
        continue;
      }
      const ChFi3d_Overflow anOverflow = myBuilder.OverflowOf(myBuilder.Value(IC));
      for (int J = 1; J <= NbEdges(IC); ++J)
      {
        aPart->Add(Radius(IC), Edge(IC, J));
        aPart->SetOverflow(Edge(IC, J), anOverflow);
      }
      // the section of the contour, a conic or of curvature continuous, as asked
      const occ::handle<ChFiDS_FilSpine> aSpine =
        occ::down_cast<ChFiDS_FilSpine>(myBuilder.Value(IC));
      const int aPartIC = aPart->Contour(Edge(IC, 1));
      if (!aSpine.IsNull() && aPartIC > 0)
      {
        aPart->SetSection(aSpine->Section(), aPartIC);
      }
    }
    if (myParams.has_value() && myParams->When == ParamsGiven::AfterEdges)
    {
      aPart->SetParams(myParams->Tang,
                       myParams->Tesp,
                       myParams->T2d,
                       myParams->TApp3d,
                       myParams->TolApp2d,
                       myParams->Fleche);
    }
    aPart->Build();
    if (!aPart->IsDone())
    {
      return false;
    }
  }
  BRepAlgoAPI_Common aCommon(aWithout1.Shape(), aWithout2.Shape());
  if (!aCommon.IsDone() || aCommon.HasErrors())
  {
    return false;
  }
  ShapeUpgrade_UnifySameDomain anUnify(aCommon.Shape(), true, true, true);
  anUnify.Build();
  const TopoDS_Shape& aShape  = anUnify.Shape();
  int                 aSolids = 0;
  for (TopExp_Explorer anExp(aShape, TopAbs_SOLID); anExp.More(); anExp.Next())
  {
    ++aSolids;
  }
  if (aSolids != 1 || !BRepCheck_Analyzer(aShape).IsValid())
  {
    return false;
  }
  // the history: what each part made of a shape of the body, through the common and the merge
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aResult;
  TopExp::MapShapes(aShape, TopAbs_FACE, aResult);
  const occ::handle<BRepTools_History> aMerged = anUnify.History();
  const auto                           onward  = [](BRepBuilderAPI_MakeShape&       theMaker,
                                                    const TopoDS_Shape&             theShape,
                                                    NCollection_List<TopoDS_Shape>& theOut) {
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
  };
  myLaid.Lay(aShape);
  for (const TopAbs_ShapeEnum aKind : {TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
  {
    for (TopExp_Explorer anExp(myBody, aKind); anExp.More(); anExp.Next())
    {
      if (myLaid.IsBound(anExp.Current()))
      {
        continue;
      }
      NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aSeen;
      NCollection_List<TopoDS_Shape>                         anImages;
      for (BRepFilletAPI_MakeFillet* aPart : {&aWithout1, &aWithout2})
      {
        NCollection_List<TopoDS_Shape> aMade;
        if (aKind == TopAbs_FACE)
        {
          onward(*aPart, anExp.Current(), aMade);
        }
        else
        {
          aMade = aPart->Generated(anExp.Current());
        }
        for (NCollection_List<TopoDS_Shape>::Iterator aM(aMade); aM.More(); aM.Next())
        {
          NCollection_List<TopoDS_Shape> aCommoned;
          onward(aCommon, aM.Value(), aCommoned);
          for (NCollection_List<TopoDS_Shape>::Iterator aC(aCommoned); aC.More(); aC.Next())
          {
            NCollection_List<TopoDS_Shape> aFinal;
            if (!aMerged->IsRemoved(aC.Value()))
            {
              aFinal = aMerged->Modified(aC.Value());
              if (aFinal.IsEmpty())
              {
                aFinal.Append(aC.Value());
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
        }
      }
      myLaid.Bind(anExp.Current(), anImages);
    }
  }
  return true;
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::Build(const Message_ProgressRange& theRange)
{
  myLaid.Clear();
  myBuilder.Compute(theRange);
  // done with no face made is not done (BRepFilletAPI_MadeAFace)
  const bool isDone = myBuilder.IsDone() && BRepFilletAPI_MadeAFace(myBuilder, myBody);
  // EVERY EDGE OF A BOX AT HALF ITS LEAST SIDE, refused by the walk where a face is eaten to a
  // point, is the box swept by a ball, laid directly
  // laid otherwise only in a build its caller asked for, not in a part of a composition, and with
  // no corner set back
  if (!isDone && !myBuilder.IsStopped() && myLaysOtherwise == LaysOtherwise::Yes
      && myBuilder.CornerSetback() <= 0.0)
  {
    const double aRadius = OneRadiusOnEveryEdge();
    // TWO CONTOURS APART MEETING PAST THE SHORT STRIPE BETWEEN THEM (the top edges of a block of 10
    // whose upright edge is bevelled 0.5, rounded R2: each mitre with the bevel's rounding is laid
    // on its own and the first cuts that stripe past its other end) are the common of the fillet
    // without each of them: 982.481443909 against the rule of the three rounded half-spaces
    // 982.481444021
    if ((aRadius > 0.0
         && BRepFilletAPI_RoundedBox::Lay(myBody, aRadius, Precision::Confusion(), myLaid))
        || ComposeAcrossTheCrossing())
    {
      Done();
      myShape = myLaid.Shape();
      for (TopExp_Explorer ex(myShape, TopAbs_FACE); ex.More(); ex.Next())
      {
        myMap.Add(ex.Current());
      }
      return;
    }
  }
  if (isDone)
  {
    Done();
    myShape = myBuilder.Shape();

    // creation of the Map.
    TopExp_Explorer ex;
    for (ex.Init(myShape, TopAbs_FACE); ex.More(); ex.Next())
    {
      myMap.Add(ex.Current());
    }
  }
}

//=================================================================================================

void BRepFilletAPI_MakeFillet::Reset()
{
  NotDone();
  myLaid.Clear();
  myBuilder.Reset();
  myMap.Clear();
}

//=================================================================================================

int BRepFilletAPI_MakeFillet::NbSurfaces() const
{
  return (myBuilder.Builder()->DataStructure())->NbSurfaces();
}

//=================================================================================================

const NCollection_List<TopoDS_Shape>& BRepFilletAPI_MakeFillet::NewFaces(const int I)
{
  // the faces as the result holds them: a flat face laid on its plane is given as laid
  myNewFaces.Clear();
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(myBuilder.Builder()->NewFaces(I)); anIt.More();
       anIt.Next())
  {
    myNewFaces.Append(myBuilder.AsLaid(anIt.Value()));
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
      myGenerated.Append(myBuilder.AsLaid(aRebuilt != nullptr ? *aRebuilt : It.Value()));
    }
  }
  if (myGenerated.IsEmpty())
  {
    if (const TopoDS_Shape* aRebuilt = myBuilder.Builder()->RebuiltFace(F))
    {
      myGenerated.Append(myBuilder.AsLaid(*aRebuilt));
    }
  }
  return myGenerated;
}

//=================================================================================================

bool BRepFilletAPI_MakeFillet::IsDeleted(const TopoDS_Shape& F)
{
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
