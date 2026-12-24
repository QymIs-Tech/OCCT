// Created on: 1993-12-15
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

#include <Adaptor2d_Curve2d.hxx>
#include <Standard_ErrorHandler.hxx>
#include <NCollection_Map.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <GeomAPI_IntCS.hxx>
#include <gp.hxx>
#include <NCollection_DataMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <ElSLib.hxx>
#include <GeomFill_BSplineCurves.hxx>
#include <GeomLib_Tool.hxx>
#include <GeomAPI_IntSS.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <gp_Pln.hxx>
#include <ChFiKPart_ComputeData_Fcts.hxx>
#include <Geom2d_Line.hxx>
#include <Geom_Line.hxx>
#include <Geom_Circle.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <TopOpeBRepDS_Surface.hxx>
#include <TopOpeBRepDS_Curve.hxx>
#include <NCollection_Array2.hxx>
#include <GeomConvert.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom2dConvert.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <BSplCLib.hxx>
#include <Blend_FuncInv.hxx>
#include <BRepBlend_Line.hxx>
#include <BRepLib_MakeFace.hxx>
#include <BRepLProp_SLProps.hxx>
#include <BRepTools.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRepTopAdaptor_TopolTool.hxx>
#include <ChFi3d.hxx>
#include <ChFi3d_Builder.hxx>
#include <ChFi3d_Builder_0.hxx>
#include <ChFiDS_ChamfSpine.hxx>
#include <ChFiDS_CommonPoint.hxx>
#include <ChFiDS_ElSpine.hxx>
#include <ChFiDS_ErrorStatus.hxx>
#include <ChFiDS_FilSpine.hxx>
#include <BRep_Tool.hxx>
#include <ChFiDS_FaceInterference.hxx>
#include <ChFiDS_SurfData.hxx>
#include <NCollection_Sequence.hxx>
#include <NCollection_HSequence.hxx>
#include <NCollection_List.hxx>
#include <ChFiDS_Spine.hxx>
#include <ChFiDS_State.hxx>
#include <ChFiDS_Stripe.hxx>
#include <ChFiKPart_ComputeData.hxx>
#include <ElCLib.hxx>
#include <Extrema_ExtPS.hxx>
#include <Extrema_LocateExtPC.hxx>
#include <Extrema_POnCurv.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_Surface.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomProjLib.hxx>
#include <GeomFill_ConstrainedFilling.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <gp_XYZ.hxx>
#include <math_Vector.hxx>
#include <Precision.hxx>
#include <Standard_NotImplemented.hxx>
#include <NCollection_Array1.hxx>
#include <Standard_Integer.hxx>
#include <TopAbs.hxx>
#include <gp_Ax3.hxx>
#include <vector>
#include <TopAbs_Orientation.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopOpeBRepBuild_HBuilder.hxx>
#include <TopOpeBRepDS_HDataStructure.hxx>

namespace
{

// Simple wrapper over BRep_Tool::CurveOnSurface to get the 2d curve of an edge on a face
// without caring about the first and last parameters of the curve.
static inline occ::handle<Geom2d_Curve> getCurveOnSurface(const TopoDS_Edge& theEdge,
                                                          const TopoDS_Face& theFace)
{
  if (theEdge.IsNull() || theFace.IsNull())
  {
    return occ::handle<Geom2d_Curve>();
  }

  double aFirstParam = 0.;
  double aLastParam  = 0.;
  return BRep_Tool::CurveOnSurface(theEdge, theFace, aFirstParam, aLastParam);
}

//===================================================================
//   Definition by a plane
//
// It is considered that P1 and P2 are points associated to commonpoints compoint1 and
// compoint2, while E1 and E2 are edges containing P1 and P2.
// The plane containing three directions D12 T1 T2  ou  D12 represente la direction formee
// par les points P1 et P2, T1 la tangente de E1 en P1 et T2 la tangente de
// E2 en P2 is found (if exists).
// Then fillet HConge is intersected by this plane
// to find associated curve 3d C3d and the curve 2d.
//
//====================================================================
static void ChFi3d_CoupeParPlan(const ChFiDS_CommonPoint&         compoint1,
                                const ChFiDS_CommonPoint&         compoint2,
                                occ::handle<GeomAdaptor_Surface>& HConge,
                                const gp_Pnt2d&                   UV1,
                                const gp_Pnt2d&                   UV2,
                                const double                      tol3d,
                                const double                      tol2d,
                                occ::handle<Geom_Curve>&          C3d,
                                occ::handle<Geom2d_Curve>&        pcurve,
                                double&                           tolreached,
                                double&                           Pardeb,
                                double&                           Parfin,
                                bool&                             plane)
{
  plane = true;
  if (compoint1.IsOnArc() && compoint2.IsOnArc())
  {
    gp_Pnt            P1, P2;
    BRepAdaptor_Curve BCurv1(compoint1.Arc());
    BRepAdaptor_Curve BCurv2(compoint2.Arc());
    double            parE1, parE2;
    parE1 = compoint1.ParameterOnArc();
    parE2 = compoint2.ParameterOnArc();
    gp_Vec t1, t2;
    BCurv1.D1(parE1, P1, t1);
    BCurv2.D1(parE2, P2, t2);
    gp_Dir                  tgt1(t1);
    gp_Dir                  tgt2(t2);
    gp_Vec                  v12(P2.X() - P1.X(), P2.Y() - P1.Y(), P2.Z() - P1.Z());
    gp_Dir                  d12(v12);
    gp_Dir                  nor  = tgt1.Crossed(d12);
    occ::handle<Geom_Plane> Plan = new Geom_Plane(P1, nor);
    double                  scal;
    scal = std::abs(nor.Dot(tgt2));
    if (scal < 0.01)
    {
      occ::handle<GeomAdaptor_Surface> HPlan = new GeomAdaptor_Surface(Plan);
      occ::handle<Geom2d_Curve>        C2dint2;
      NCollection_Array1<double>       Pdeb(1, 4), Pfin(1, 4);
      GeomAdaptor_Surface              AS(Plan);
      Extrema_ExtPS                    anExtPS(P1,
                            AS,
                            AS.FirstUParameter(),
                            AS.LastUParameter(),
                            AS.FirstVParameter(),
                            AS.LastVParameter(),
                            1.e-3,
                            1.e-3,
                            Extrema_ExtFlag_MIN);
      double                           u1, v1;
      anExtPS.Point(1).Parameter(u1, v1);
      Pdeb(1) = UV1.X();
      Pdeb(2) = UV1.Y();
      Pdeb(3) = u1;
      Pdeb(4) = v1;
      anExtPS.Perform(P2);
      anExtPS.Point(1).Parameter(u1, v1);
      Pfin(1) = UV2.X();
      Pfin(2) = UV2.Y();
      Pfin(3) = u1;
      Pfin(4) = v1;
      if (ChFi3d_ComputeCurves(HConge,
                               HPlan,
                               Pdeb,
                               Pfin,
                               C3d,
                               pcurve,
                               C2dint2,
                               tol3d,
                               tol2d,
                               tolreached))
      {
        Pardeb = C3d->FirstParameter();
        Parfin = C3d->LastParameter();
      }
      else
      {
        plane = false;
      }
    }
    else
    {
      plane = false;
    }
  }
  else
  {
    plane = false;
  }
}

//=================================================================================================

static bool isTangentToArc(const ChFiDS_CommonPoint& aCommonPoint, const double anAngularTolerance)
{
  if (!aCommonPoint.HasVector())
  {
    return false;
  }

  double                        aDummyParam1, aDummyParam2; // Not used.
  const occ::handle<Geom_Curve> anArcCurve =
    BRep_Tool::Curve(aCommonPoint.Arc(), aDummyParam1, aDummyParam2);

  gp_Pnt aDummyPoint;  // Not used.
  gp_Vec anArcTangent; // Tangent to the arc at the common point.
  anArcCurve->D1(aCommonPoint.ParameterOnArc(), aDummyPoint, anArcTangent);

  const gp_Vec aCommonPointVector = aCommonPoint.Vector();
  return aCommonPointVector.IsParallel(anArcTangent, anAngularTolerance);
}

//=================================================================================================

static bool BonVoisin(const gp_Pnt&                     Point,
                      occ::handle<BRepAdaptor_Surface>& HS,
                      TopoDS_Face&                      F,
                      occ::handle<GeomAdaptor_Surface>& plane,
                      const TopoDS_Edge&                cured,
                      double&                           XDep,
                      double&                           YDep,
                      const ChFiDS_Map&                 EFMap,
                      const double                      tol3d)
{
  bool                           bonvoisin = true;
  double                         winter;
  gp_Pnt                         papp = HS->Value(XDep, YDep);
  double                         dist = RealLast();
  occ::handle<BRepAdaptor_Curve> hc   = new BRepAdaptor_Curve();
  occ::handle<Geom2d_Curve>      PC;
  bool                           found = false;

  TopExp_Explorer Ex;
  for (Ex.Init(F, TopAbs_EDGE); Ex.More(); Ex.Next())
  {
    const TopoDS_Edge& ecur = TopoDS::Edge(Ex.Current());
    if (!ecur.IsSame(cured))
    {
      hc->Initialize(ecur);
      double tolc = hc->Resolution(tol3d);
      if (ChFi3d_InterPlaneEdge(plane, hc, winter, true, tolc))
      {
        gp_Pnt np    = hc->Value(winter);
        double ndist = np.SquareDistance(papp);
        if (ndist < dist)
        {
          NCollection_List<TopoDS_Shape>::Iterator It;
          TopoDS_Face                              ff;
          bool                                     isclosed = BRep_Tool::IsClosed(ecur, F);
          bool isreallyclosed                               = BRepTools::IsReallyClosed(ecur, F);
          for (It.Initialize(EFMap(ecur)); It.More(); It.Next())
          {
            ff          = TopoDS::Face(It.Value());
            bool issame = ff.IsSame(F);
            //  Modified by Sergey KHROMOV - Fri Dec 21 17:12:48 2001 Begin
            // 	    bool istg =
            // 	      BRep_Tool::Continuity(ecur,ff,F) != GeomAbs_C0;
            bool istg = ChFi3d::IsTangentFaces(ecur, ff, F);
            //  Modified by Sergey KHROMOV - Fri Dec 21 17:12:51 2001 End
            if ((!issame || (issame && isreallyclosed)) && istg)
            {
              found            = true;
              TopoDS_Edge newe = ecur;
              newe.Orientation(TopAbs_FORWARD);
              dist = ndist;
              HS->Initialize(ff);
              if (isclosed && !isreallyclosed)
              {
                TopoDS_Face fff = ff;
                fff.Orientation(TopAbs_FORWARD);
                TopExp_Explorer Ex2;
                for (Ex2.Init(fff, TopAbs_EDGE); Ex2.More(); Ex2.Next())
                {
                  if (newe.IsSame(Ex2.Current()))
                  {
                    newe = TopoDS::Edge(Ex2.Current());
                    PC   = getCurveOnSurface(newe, fff);
                    break;
                  }
                }
              }
              else
              {
                PC = getCurveOnSurface(newe, ff);
              }
              PC->Value(winter).Coord(XDep, YDep);
              if (issame)
              {
                gp_Pnt spt;
                gp_Vec sdu, sdv, nors;
                HS->D1(XDep, YDep, spt, sdu, sdv);
                nors = sdu.Crossed(sdv);
                gp_Pnt cpt;
                gp_Vec cd;
                hc->D1(winter, cpt, cd);
                gp_Vec      vref(Point, cpt);
                TopoDS_Face fff = ff;
                fff.Orientation(TopAbs_FORWARD);
                if (vref.Dot(nors.Crossed(cd)) < 0.)
                {
                  newe.Orientation(TopAbs_REVERSED);
                }
                PC = getCurveOnSurface(newe, fff);
                PC->Value(winter).Coord(XDep, YDep);
              }
              break;
            }
          }
        }
      }
    }
  }
  if (!found)
  {
    bonvoisin = false;
  }
  return bonvoisin;
}

//=================================================================================================

static bool Projection(Extrema_ExtPC&         PExt,
                       const gp_Pnt&          P,
                       const Adaptor3d_Curve& C,
                       double&                W,
                       double                 Tol)
{
  double Dist2, daux2;
  Dist2 = C.Value(W).SquareDistance(P);

  // It is checked if it is not already a solution
  if (Dist2 < Tol * Tol)
  {
    return true;
  }

  bool Ok = false;

  // On essai une resolution initialise
  Extrema_LocateExtPC ext(P, C, W, Tol / 10);
  if (ext.IsDone())
  {
    daux2 = C.Value(ext.Point().Parameter()).SquareDistance(P);
    if (daux2 < Dist2)
    {
      W     = ext.Point().Parameter();
      Dist2 = daux2;
      Ok    = true;
      if (Dist2 < Tol * Tol)
      {
        return true;
      }
    }
  }

  // Global resolution
  PExt.Perform(P);
  if (PExt.IsDone())
  {
    for (int ii = 1; ii <= PExt.NbExt(); ii++)
    {
      if (PExt.SquareDistance(ii) < Dist2)
      {
        Dist2 = PExt.SquareDistance(ii);
        W     = PExt.Point(ii).Parameter();
        Ok    = true;
      }
    }
  }
  return Ok;
}

//=================================================================================================

static void TgtKP(const occ::handle<ChFiDS_SurfData>& CD,
                  const occ::handle<ChFiDS_Spine>&    Spine,
                  const int                           iedge,
                  const bool                          isfirst,
                  gp_Pnt&                             ped,
                  gp_Vec&                             ded)
{
  double                   wtg = CD->InterferenceOnS1().Parameter(isfirst);
  const BRepAdaptor_Curve& bc  = Spine->CurrentElementarySpine(iedge);
  if (Spine->Edges(iedge).Orientation() == TopAbs_FORWARD)
  {
    bc.D1(wtg + bc.FirstParameter(), ped, ded);
  }
  else
  {
    bc.D1(-wtg + bc.LastParameter(), ped, ded);
    ded.Reverse();
  }
  ded.Normalize();
}

//=======================================================================
// function : IsInput
// purpose  : Checks if a vector belongs to a Face
//=======================================================================

static bool IsInput(const gp_Vec& Vec, const TopoDS_Vertex& Ve, const TopoDS_Face& Fa)
{
  TopExp_Explorer        FaceExp(Fa, TopAbs_WIRE);
  BRepTools_WireExplorer WireExp;
  int                    Trouve = 0;
  TopoDS_Wire            W;
  TopoDS_Edge            E;
  TopoDS_Vertex          Vf, Vl;
  gp_Vec                 Vec3d[2];
  gp_Pnt                 Point;

  // Find edges and compute 3D vectors
  for (; (FaceExp.More() && (Trouve < 2)); FaceExp.Next())
  {
    W = TopoDS::Wire(FaceExp.Current());
    for (Trouve = 0, WireExp.Init(W); WireExp.More() && (Trouve < 2); WireExp.Next())
    {
      E = TopoDS::Edge(WireExp.Current());
      TopExp::Vertices(E, Vf, Vl);
      if (Vf.IsSame(Ve))
      {
        BRepAdaptor_Curve Cb(E);
        Cb.D1(BRep_Tool::Parameter(Ve, E), Point, Vec3d[Trouve]);
        Trouve++;
      }
      else if (Vl.IsSame(Ve))
      {
        BRepAdaptor_Curve Cb(E);
        Cb.D1(BRep_Tool::Parameter(Ve, E), Point, Vec3d[Trouve]);
        Vec3d[Trouve].Reverse();
        Trouve++;
      }
    }
  }
  if (Trouve < 2)
  {
    return false;
  }
  // Calculate the normal and the angles in the associated vector plane
  gp_Vec Normal;
  Normal = Vec3d[0] ^ Vec3d[1];
  if (Normal.SquareMagnitude() < Precision::Confusion())
  { // Colinear case
    return (Vec.IsParallel(Vec3d[0], Precision::Confusion()));
  }

  double amin, amax;
  amax = Vec3d[1].AngleWithRef(Vec3d[0], Normal);
  if (amax < 0)
  {
    amin = amax;
    amax = 0;
  }
  else
  {
    amin = 0;
  }

  // Projection of the vector
  gp_Ax3  Axe(Point, Normal, Vec3d[0]);
  gp_Trsf Transf;
  Transf.SetTransformation(Axe);
  gp_XYZ coord = Vec.XYZ();
  Transf.Transforms(coord);
  coord.SetZ(0);
  Transf.Invert();
  Transf.Transforms(coord);
  gp_Vec theProj(coord);

  // and finally...
  double Angle = theProj.AngleWithRef(Vec3d[0], Normal);
  return ((Angle >= amin) && (Angle <= amax));
}

//=================================================================================================

static bool IsG1(const ChFiDS_Map&  TheMap,
                 const TopoDS_Edge& E,
                 const TopoDS_Face& FRef,
                 TopoDS_Face&       FVoi)
{
  NCollection_List<TopoDS_Shape>::Iterator It;
  // Find a neighbor of E different from FRef (general case).
  for (It.Initialize(TheMap(E)); It.More(); It.Next())
  {
    if (!TopoDS::Face(It.Value()).IsSame(FRef))
    {
      FVoi = TopoDS::Face(It.Value());
      //  Modified by Sergey KHROMOV - Fri Dec 21 17:09:32 2001 Begin
      //    if (BRep_Tool::Continuity(E,FRef,FVoi) != GeomAbs_C0) {
      if (ChFi3d::IsTangentFaces(E, FRef, FVoi))
      {
        //  Modified by Sergey KHROMOV - Fri Dec 21 17:09:33 2001 End
        return true;
      }
    }
  }
  // If is was not found it is checked if E is a cutting edge,
  // in which case FVoi = FRef is returned (less frequent case).
  TopExp_Explorer    Ex;
  bool               orset  = false;
  TopAbs_Orientation orient = TopAbs_FORWARD;
  TopoDS_Edge        ed;
  for (Ex.Init(FRef, TopAbs_EDGE); Ex.More(); Ex.Next())
  {
    ed = TopoDS::Edge(Ex.Current());
    if (ed.IsSame(E))
    {
      if (!orset)
      {
        orient = ed.Orientation();
        orset  = true;
      }
      else if (ed.Orientation() == TopAbs::Reverse(orient))
      {
        FVoi = FRef;
        //  Modified by Sergey KHROMOV - Fri Dec 21 17:15:12 2001 Begin
        //  if (BRep_Tool::Continuity(E,FRef,FRef) >= GeomAbs_G1)
        return ChFi3d::IsTangentFaces(E, FRef, FRef);
      }
    }
  }
  return false;
}

//=======================================================================
// function : SearchFaceOnV
// purpose  : Finds the output face(s) of the path by a vertex
//           The following criteria should be followed
//         -1 : The face shares regular edges with FRef
//              (too hard condition that should be reconsidered)
//         -2 : The vector starting in CommonPoint "belongs" to the face
//========================================================================
static int SearchFaceOnV(const ChFiDS_CommonPoint& Pc,
                         const TopoDS_Face&        FRef,
                         const ChFiDS_Map&         VEMap,
                         const ChFiDS_Map&         EFMap,
                         TopoDS_Face&              F1,
                         TopoDS_Face&              F2)
{
  // it is checked that it leaves the current face.
  bool FindFace = IsInput(Pc.Vector(), Pc.Vertex(), FRef);
  if (FindFace)
  {
    FindFace = IsInput(Pc.Vector().Reversed(), Pc.Vertex(), FRef);
  }
  // If it does not leave, it is finished
  if (FindFace)
  {
    F1 = FRef;
    return 1;
  }
  int                                      Num = 0;
  bool                                     Trouve;
  NCollection_List<TopoDS_Shape>::Iterator ItE, ItF;
  TopoDS_Edge                              E;
  TopoDS_Face                              FVoi;

  for (ItE.Initialize(VEMap(Pc.Vertex())); ItE.More() && (Num < 2); ItE.Next())
  {
    E = TopoDS::Edge(ItE.Value());
    for (ItF.Initialize(EFMap(E)), Trouve = false; ItF.More() && (!Trouve); ItF.Next())
    {
      if (TopoDS::Face(ItF.Value()).IsSame(FRef))
      {
        Trouve = true;
      }
    }
    if (Trouve)
    {
      Trouve = IsG1(EFMap, E, FRef, FVoi);
    }
    if (Trouve)
    {
      Trouve = IsInput(Pc.Vector(), Pc.Vertex(), FVoi);
    }
    if (Trouve)
    {
      if (Num == 0)
      {
        F1 = FVoi;
      }
      else
      {
        F2 = FVoi;
      }
      Num++;
    }
  }
  return Num;
}

//=======================================================================
// function : ChangeTransition
// purpose  : Changes the transition of the second common Point, when the surface
//           does not cross the arc
//           As it is supposed that the support Faces are the same, it is enough
//           to examine the cas of cutting edges.
//========================================================================
static void ChangeTransition(const ChFiDS_CommonPoint&                       Precedant,
                             ChFiDS_CommonPoint&                             Courant,
                             int                                             FaceIndex,
                             const occ::handle<TopOpeBRepDS_HDataStructure>& DS)
{
  bool                      tochange = true;
  const TopoDS_Face&        F        = TopoDS::Face(DS->Shape(FaceIndex));
  const TopoDS_Edge&        Arc      = Precedant.Arc();
  occ::handle<Geom2d_Curve> PCurve1, PCurve2;
  PCurve1                  = getCurveOnSurface(Arc, F);
  TopoDS_Shape aLocalShape = Arc.Reversed();
  PCurve2                  = getCurveOnSurface(TopoDS::Edge(aLocalShape), F);
  // a cutting edge asks a small geometric test of the vector the walk crossed it with; a point laid
  // on an arc by a particular case (the step of a lip) has none, and keeps the transition reversed
  if (PCurve1 != PCurve2 && Precedant.HasVector())
  {
    // This is a cutting edge, it is necessary to make a small Geometric test
    gp_Vec            tgarc;
    gp_Pnt            P;
    BRepAdaptor_Curve AC(Arc);
    AC.D1(Precedant.ParameterOnArc(), P, tgarc);
    tochange = tgarc.IsParallel(Precedant.Vector(), Precision::Confusion());
  }

  if (tochange)
  {
    Courant.SetArc(Precision::Confusion(),
                   Arc,
                   Precedant.ParameterOnArc(),
                   TopAbs::Reverse(Precedant.TransitionOnArc()));
  }
}
} // namespace

//=======================================================================
// function : CallPerformSurf
// purpose  : Encapsulates call to PerformSurf/SimulSurf
//========================================================================

void ChFi3d_Builder::CallPerformSurf(occ::handle<ChFiDS_Stripe>&                         Stripe,
                                     const bool                                          Simul,
                                     NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& SeqSD,
                                     occ::handle<ChFiDS_SurfData>&                       SD,
                                     const occ::handle<ChFiDS_ElSpine>&                  HGuide,
                                     const occ::handle<ChFiDS_Spine>&                    Spine,
                                     const occ::handle<BRepAdaptor_Surface>&             HS1,
                                     const occ::handle<BRepAdaptor_Surface>&             HS3,
                                     const gp_Pnt2d&                                     pp1,
                                     const gp_Pnt2d&                                     pp3,
                                     const occ::handle<Adaptor3d_TopolTool>&             It1,
                                     const occ::handle<BRepAdaptor_Surface>&             HS2,
                                     const occ::handle<BRepAdaptor_Surface>&             HS4,
                                     const gp_Pnt2d&                                     pp2,
                                     const gp_Pnt2d&                                     pp4,
                                     const occ::handle<Adaptor3d_TopolTool>&             It2,
                                     const double                                        MaxStep,
                                     const double                                        Fleche,
                                     const double /*TolGuide*/,
                                     double&    First,
                                     double&    Last,
                                     const bool Inside,
                                     const bool /*Appro*/,
                                     const bool                        forward,
                                     const bool                        RecOnS1,
                                     const bool                        RecOnS2,
                                     math_Vector&                      Soldep,
                                     int&                              intf,
                                     int&                              intl,
                                     occ::handle<BRepAdaptor_Surface>& Surf1,
                                     occ::handle<BRepAdaptor_Surface>& Surf2)
{
  occ::handle<BRepAdaptor_Surface> HSon1, HSon2;
  HSon1 = HS1;
  HSon2 = HS2;
  // Definition of the domain of path It1, It2
  It1->Initialize((const occ::handle<Adaptor3d_Surface>&)HSon1);
  It2->Initialize((const occ::handle<Adaptor3d_Surface>&)HSon2);

  TopAbs_Orientation Or1   = HS1->Face().Orientation();
  TopAbs_Orientation Or2   = HS2->Face().Orientation();
  int                Choix = ChFi3d::NextSide(Or1,
                               Or2,
                               Stripe->OrientationOnFace1(),
                               Stripe->OrientationOnFace2(),
                               Stripe->Choix());
  Soldep(1)                = pp1.X();
  Soldep(2)                = pp1.Y();
  Soldep(3)                = pp2.X();
  Soldep(4)                = pp2.Y();

  double thef = First, thel = Last;
  bool   isdone;

  if (Simul)
  {
    isdone = SimulSurf(SD,
                       HGuide,
                       Spine,
                       Choix,
                       HS1,
                       It1,
                       HS2,
                       It2,
                       tolesp,
                       First,
                       Last,
                       Inside,
                       Inside,
                       forward,
                       RecOnS1,
                       RecOnS2,
                       Soldep,
                       intf,
                       intl);
  }
  else
  {
    isdone = PerformSurf(SeqSD,
                         HGuide,
                         Spine,
                         Choix,
                         HS1,
                         It1,
                         HS2,
                         It2,
                         MaxStep,
                         Fleche,
                         tolesp,
                         First,
                         Last,
                         Inside,
                         Inside,
                         forward,
                         RecOnS1,
                         RecOnS2,
                         Soldep,
                         intf,
                         intl);
  }

  // Case of error
  if (!isdone)
  {
    First        = thef;
    Last         = thel;
    bool reprise = false;
    if (!HS3.IsNull())
    {
      HSon1 = HS3;
      It1->Initialize((const occ::handle<Adaptor3d_Surface>&)HS3);
      Or1       = HS3->Face().Orientation();
      Soldep(1) = pp3.X();
      Soldep(2) = pp3.Y();
      reprise   = true;
    }
    else if (!HS4.IsNull())
    {
      HSon2 = HS4;
      It2->Initialize((const occ::handle<Adaptor3d_Surface>&)HS4);
      Or2       = HS4->Face().Orientation();
      Soldep(3) = pp4.X();
      Soldep(4) = pp4.Y();
      reprise   = true;
    }

    if (reprise)
    {
      Choix = ChFi3d::NextSide(Or1,
                               Or2,
                               Stripe->OrientationOnFace1(),
                               Stripe->OrientationOnFace2(),
                               Stripe->Choix());
      if (Simul)
      {
        isdone = SimulSurf(SD,
                           HGuide,
                           Spine,
                           Choix,
                           HSon1,
                           It1,
                           HSon2,
                           It2,
                           tolesp,
                           First,
                           Last,
                           Inside,
                           Inside,
                           forward,
                           RecOnS1,
                           RecOnS2,
                           Soldep,
                           intf,
                           intl);
      }
      else
      {
        isdone = PerformSurf(SeqSD,
                             HGuide,
                             Spine,
                             Choix,
                             HSon1,
                             It1,
                             HSon2,
                             It2,
                             MaxStep,
                             Fleche,
                             tolesp,
                             First,
                             Last,
                             Inside,
                             Inside,
                             forward,
                             RecOnS1,
                             RecOnS2,
                             Soldep,
                             intf,
                             intl);
      }
    }
  }
  Surf1 = HSon1;
  Surf2 = HSon2;
}

//=======================================================================
// function : StripeOrientation
// purpose  : Calculates the reference orientation determining the
//           concave face for construction of the fillet.
//=======================================================================

bool ChFi3d_Builder::StripeOrientations(const occ::handle<ChFiDS_Spine>& Spine,
                                        TopAbs_Orientation&              Or1,
                                        TopAbs_Orientation&              Or2,
                                        int&                             ChoixConge) const
{
  // NCollection_List<TopoDS_Shape>::Iterator It;
  BRepAdaptor_Surface Sb1, Sb2;
  TopAbs_Orientation  Of1, Of2;
  TopoDS_Face         ff1, ff2;
  TopoDS_Edge         anEdge    = Spine->Edges(1);
  TopoDS_Face         FirstFace = TopoDS::Face(myEdgeFirstFace(anEdge));
  ChFi3d_conexfaces(anEdge, ff1, ff2, myEFMap);
  if (ff2.IsSame(FirstFace))
  {
    TopoDS_Face TmpFace = ff1;
    ff1                 = ff2;
    ff2                 = TmpFace;
  }
  Of1 = ff1.Orientation();
  ff1.Orientation(TopAbs_FORWARD);
  // the side read as in ChFi3d_EdgeState: unbounded but on a BSpline or Bezier surface
  Sb1 = ChFi3d_SideSurface(ff1);
  Of2 = ff2.Orientation();
  ff2.Orientation(TopAbs_FORWARD);
  Sb2 = ChFi3d_SideSurface(ff2);

  ChoixConge = ChFi3d::ConcaveSide(Sb1, Sb2, Spine->Edges(1), Or1, Or2, &myFaceTools);
  Or1        = TopAbs::Compose(Or1, Of1);
  Or2        = TopAbs::Compose(Or2, Of2);
  return true;
}

//=================================================================================================

void ChFi3d_Builder::ConexFaces(const occ::handle<ChFiDS_Spine>&  Spine,
                                const int                         IEdge,
                                occ::handle<BRepAdaptor_Surface>& HS1,
                                occ::handle<BRepAdaptor_Surface>& HS2) const
{
  if (HS1.IsNull())
  {
    HS1 = new BRepAdaptor_Surface();
  }
  if (HS2.IsNull())
  {
    HS2 = new BRepAdaptor_Surface();
  }
  BRepAdaptor_Surface& Sb1 = *HS1;
  BRepAdaptor_Surface& Sb2 = *HS2;

  TopoDS_Face ff1, ff2;
  TopoDS_Edge anEdge = Spine->Edges(IEdge);
  ChFi3d_conexfaces(Spine->Edges(IEdge), ff1, ff2, myEFMap);

  TopoDS_Face FirstFace = TopoDS::Face(myEdgeFirstFace(anEdge));
  if (ff2.IsSame(FirstFace))
  {
    TopoDS_Face TmpFace = ff1;
    ff1                 = ff2;
    ff2                 = TmpFace;
  }

  myFaceTools.InitBounded(Sb1, ff1);
  myFaceTools.InitBounded(Sb2, ff2);
}

//=================================================================================================

//! A face on the surface of theFace extended past its bounds, as far again each way (a plane
//! unbounded), so that a blend keeps touching that surface past an edge of the face; the
//! orientation of theFace kept. Null where the surface cannot be laid so.
static TopoDS_Face ChFi3d_ExtendedFace(const TopoDS_Face& theFace)
{
  const occ::handle<Geom_Surface> aSurface = BRep_Tool::Surface(theFace);
  if (aSurface.IsNull())
  {
    return TopoDS_Face();
  }
  TopoDS_Face anExtended;
  if (!occ::down_cast<Geom_Plane>(aSurface).IsNull())
  {
    anExtended = BRepLib_MakeFace(aSurface, Precision::Confusion());
  }
  else
  {
    double aU1 = 0.0, aU2 = 0.0, aV1 = 0.0, aV2 = 0.0;
    BRepTools::UVBounds(theFace, aU1, aU2, aV1, aV2);
    double aSU1 = 0.0, aSU2 = 0.0, aSV1 = 0.0, aSV2 = 0.0;
    aSurface->Bounds(aSU1, aSU2, aSV1, aSV2);
    const double aDU = aU2 - aU1;
    const double aDV = aV2 - aV1;
    const double aU0 = aSurface->IsUPeriodic() ? aU1 - aDU : std::max(aSU1, aU1 - aDU);
    const double aU3 = aSurface->IsUPeriodic() ? aU2 + aDU : std::min(aSU2, aU2 + aDU);
    const double aV0 = aSurface->IsVPeriodic() ? aV1 - aDV : std::max(aSV1, aV1 - aDV);
    const double aV3 = aSurface->IsVPeriodic() ? aV2 + aDV : std::min(aSV2, aV2 + aDV);
    BRepLib_MakeFace aMake(aSurface, aU0, aU3, aV0, aV3, Precision::Confusion());
    if (!aMake.IsDone())
    {
      return TopoDS_Face();
    }
    anExtended = aMake.Face();
  }
  anExtended.Orientation(theFace.Orientation());
  return anExtended;
}

//! theUV moved by whole periods of the surface of theFace into the range of theFace's parameters:
//! a face laid on a periodic surface past 0 has its range moved into the first period (the foot of
//! a boss, a torus face of 0..60 deg, extended to -60..120 deg lies at 300..480 deg), and a point
//! read in the parameters of the face it extends falls outside it unless moved so.
static gp_Pnt2d ChFi3d_InPeriodOf(const TopoDS_Face& theFace, const gp_Pnt2d& theUV)
{
  const occ::handle<Geom_Surface> aSurface = BRep_Tool::Surface(theFace);
  if (aSurface.IsNull())
  {
    return theUV;
  }
  double aU1 = 0.0, aU2 = 0.0, aV1 = 0.0, aV2 = 0.0;
  BRepTools::UVBounds(theFace, aU1, aU2, aV1, aV2);
  double       aU   = theUV.X();
  double       aV   = theUV.Y();
  const double aTol = Precision::PConfusion();
  // the fewest whole periods that bring theX into [theLo, theHi], or theX where none does
  const auto anInto =
    [aTol](const double theX, const double theLo, const double theHi, const double theT) {
      if (theX < theLo - aTol)
      {
        const double aShifted = theX + theT * std::ceil((theLo - aTol - theX) / theT);
        return aShifted <= theHi + aTol ? aShifted : theX;
      }
      if (theX > theHi + aTol)
      {
        const double aShifted = theX - theT * std::ceil((theX - theHi - aTol) / theT);
        return aShifted >= theLo - aTol ? aShifted : theX;
      }
      return theX;
    };
  if (aSurface->IsUPeriodic())
  {
    aU = anInto(aU, aU1, aU2, aSurface->UPeriod());
  }
  if (aSurface->IsVPeriodic())
  {
    aV = anInto(aV, aV1, aV2, aSurface->VPeriod());
  }
  return gp_Pnt2d(aU, aV);
}

//! Whether the contact theCP of a side on theFace stands on an arc into a face beyond that is no
//! tangent continuation of theFace - an obstacle a side kept on its surface (ChFi3d_KeepSurface)
//! walks on past - the arc not ending at theVref (the vertex the spine ends at). Not where theFace,
//! or the face beyond, is the wall another side ran off past (theOverflowed, a run-off on an arc):
//! a side on that wall lies past it, and a side running into it meets the other side there.
static bool ChFi3d_RunsIntoObstacle(const ChFiDS_Map&                          theEFMap,
                                    const ChFiDS_CommonPoint&                  theCP,
                                    const TopoDS_Face&                         theFace,
                                    const TopoDS_Vertex&                       theVref,
                                    const NCollection_List<ChFi3d_Overflowed>& theOverflowed)
{
  if (!theCP.IsOnArc() || theFace.IsNull() || !theEFMap.Contains(theCP.Arc()))
  {
    return false;
  }
  const auto isWall = [&theOverflowed](const TopoDS_Shape& theF) {
    for (NCollection_List<ChFi3d_Overflowed>::Iterator anO(theOverflowed); anO.More(); anO.Next())
    {
      if (anO.Value().RunOff.IsOnArc() && anO.Value().Beyond.IsSame(theF))
      {
        return true;
      }
    }
    return false;
  };
  if (isWall(theFace))
  {
    return false;
  }
  if (!theVref.IsNull())
  {
    for (TopExp_Explorer aV(theCP.Arc(), TopAbs_VERTEX); aV.More(); aV.Next())
    {
      if (aV.Current().IsSame(theVref))
      {
        return false;
      }
    }
  }
  for (NCollection_List<TopoDS_Shape>::Iterator aBy(theEFMap(theCP.Arc())); aBy.More(); aBy.Next())
  {
    if (aBy.Value().IsSame(theFace)
        || ChFi3d::IsTangentFaces(theCP.Arc(), theFace, TopoDS::Face(aBy.Value())))
    {
      continue;
    }
    return !isWall(aBy.Value());
  }
  return false;
}

//=======================================================================
// function : StartSol
// purpose  : Calculates a starting solution :
//           - one starts by parsing about ten points on the spine,
//           - in case of fail one finds the solution on neighbor faces;
//             section plane of edges of the adjacent face
//             and identification of the face by connection to that edge.
//=======================================================================

void ChFi3d_Builder::StartSol(const occ::handle<ChFiDS_Stripe>&      Stripe,
                              const occ::handle<ChFiDS_ElSpine>&     HGuide,
                              occ::handle<BRepAdaptor_Surface>&      HS1,
                              occ::handle<BRepAdaptor_Surface>&      HS2,
                              occ::handle<BRepTopAdaptor_TopolTool>& I1,
                              occ::handle<BRepTopAdaptor_TopolTool>& I2,
                              gp_Pnt2d&                              P1,
                              gp_Pnt2d&                              P2,
                              double&                                First) const
{
  occ::handle<ChFiDS_Spine>& Spine      = Stripe->ChangeSpine();
  ChFiDS_ElSpine&            els        = *HGuide;
  int                        nbed       = Spine->NbEdges();
  int                        nbessaimax = 3 * nbed;
  if (nbessaimax < 10)
  {
    nbessaimax = 10;
  }
  double unsurnbessaimax = 1. / nbessaimax;
  double wf              = 0.9981 * Spine->FirstParameter(1) + 0.0019 * Spine->LastParameter(1);
  double wl = 0.9973 * Spine->LastParameter(nbed) + 0.0027 * Spine->FirstParameter(nbed);

  double              TolE = 1.0e-7;
  BRepAdaptor_Surface AS;

  int                       nbessai;
  int                       iedge = 0;
  int                       RC    = Stripe->Choix();
  gp_Vec2d                  derive;
  gp_Pnt2d                  P2d;
  TopoDS_Edge               cured;
  TopoDS_Face               f1, f2;
  TopAbs_Orientation        Or1, Or2;
  int                       Choix = 0;
  math_Vector               SolDep(1, 4);
  occ::handle<Geom2d_Curve> PC;
  Extrema_ExtPC             PExt;
  PExt.Initialize(els,
                  Spine->FirstParameter(1),
                  Spine->LastParameter(nbed),
                  Precision::Confusion());
  TopAbs_State Pos1, Pos2;
  for (nbessai = 0; nbessai <= nbessaimax; nbessai++)
  {
    double t  = nbessai * unsurnbessaimax;
    double w  = wf * (1. - t) + wl * t;
    int    ie = Spine->Index(w);
    if (iedge != ie)
    {
      iedge = ie;
      cured = Spine->Edges(iedge);
      TolE  = BRep_Tool::Tolerance(cured);
      ConexFaces(Spine, iedge, HS1, HS2);
      f1  = HS1->Face();
      f2  = HS2->Face();
      Or1 = f1.Orientation();
      Or2 = f2.Orientation();
      Choix =
        ChFi3d::NextSide(Or1, Or2, Stripe->OrientationOnFace1(), Stripe->OrientationOnFace2(), RC);
    }

    double woned, ResU, ResV;
    Spine->Parameter(iedge, w, woned, true);
    cured.Orientation(TopAbs_FORWARD);
    TopoDS_Face f1forward = f1, f2forward = f2;
    f1forward.Orientation(TopAbs_FORWARD);
    f2forward.Orientation(TopAbs_FORWARD);
    PC = getCurveOnSurface(cured, f1forward);
    I1->Initialize((const occ::handle<Adaptor3d_Surface>&)HS1);
    PC->D1(woned, P1, derive);
    // There are points on the border, and internal points are found
    if (derive.Magnitude() > Precision::PConfusion())
    {
      derive.Normalize();
      derive.Rotate(M_PI / 2);
      AS.Initialize(f1);
      ResU = AS.UResolution(TolE);
      ResV = AS.VResolution(TolE);
      derive *= 2 * (std::abs(derive.X()) * ResU + std::abs(derive.Y()) * ResV);
      P2d = P1.Translated(derive);
      if (I1->Classify(P2d, std::min(ResU, ResV), false) == TopAbs_IN)
      {
        P1 = P2d;
      }
      else
      {
        P2d = P1.Translated(-derive);
        if (I1->Classify(P2d, std::min(ResU, ResV), false) == TopAbs_IN)
        {
          P1 = P2d;
        }
      }
    }
    if (f1.IsSame(f2))
    {
      cured.Orientation(TopAbs_REVERSED);
    }
    PC                                          = getCurveOnSurface(cured, f2forward);
    P2                                          = PC->Value(woned);
    const occ::handle<Adaptor3d_Surface>& HSon2 = HS2; // to avoid ambiguity
    I2->Initialize(HSon2);

    SolDep(1)                    = P1.X();
    SolDep(2)                    = P1.Y();
    SolDep(3)                    = P2.X();
    SolDep(4)                    = P2.Y();
    const BRepAdaptor_Curve& Ced = Spine->CurrentElementarySpine(iedge);
    gp_Pnt                   pnt = Ced.Value(woned);

    if (Projection(PExt, pnt, els, w, tolapp3d)
        && PerformFirstSection(Spine, HGuide, Choix, HS1, HS2, I1, I2, w, SolDep, Pos1, Pos2))
    {
      P1.SetCoord(SolDep(1), SolDep(2));
      P2.SetCoord(SolDep(3), SolDep(4));
      First = w;
      return;
    }
  }
  // No solution was found for the faces adjacent to the trajectory.
  // Now one tries the neighbor faces.
  iedge = 0;
  for (nbessai = 0; nbessai <= nbessaimax; nbessai++)
  {
    double t = nbessai * unsurnbessaimax;
    double w = wf * (1. - t) + wl * t;
    iedge    = Spine->Index(w);
    cured    = Spine->Edges(iedge);
    ConexFaces(Spine, iedge, HS1, HS2);
    f1  = HS1->Face();
    f2  = HS2->Face();
    Or1 = f1.Orientation();
    Or2 = f2.Orientation();
    Choix =
      ChFi3d::NextSide(Or1, Or2, Stripe->OrientationOnFace1(), Stripe->OrientationOnFace2(), RC);
    double woned;
    Spine->Parameter(iedge, w, woned, true);
    TopoDS_Face f1forward = f1, f2forward = f2;
    f1forward.Orientation(TopAbs_FORWARD);
    f2forward.Orientation(TopAbs_FORWARD);
    PC                                          = getCurveOnSurface(cured, f1forward);
    P1                                          = PC->Value(woned);
    PC                                          = getCurveOnSurface(cured, f2forward);
    P2                                          = PC->Value(woned);
    const occ::handle<Adaptor3d_Surface>& HSon1 = HS1; // to avoid ambiguity
    const occ::handle<Adaptor3d_Surface>& HSon2 = HS2; // to avoid ambiguity
    I1->Initialize(HSon1);
    I2->Initialize(HSon2);
    SolDep(1)                    = P1.X();
    SolDep(2)                    = P1.Y();
    SolDep(3)                    = P2.X();
    SolDep(4)                    = P2.Y();
    const BRepAdaptor_Curve& Ced = Spine->CurrentElementarySpine(iedge);
    gp_Pnt                   pnt = Ced.Value(woned);
    //    Extrema_LocateExtPC ext(pnt,els,w,1.e-8);
    //    if(ext.IsDone()){
    //      w = ext.Point().Parameter();
    if (Projection(PExt, pnt, els, w, tolapp3d))
    {
      PerformFirstSection(Spine, HGuide, Choix, HS1, HS2, I1, I2, w, SolDep, Pos1, Pos2);
      gp_Pnt P;
      gp_Vec V;
      HGuide->D1(w, P, V);
      occ::handle<Geom_Plane>          pl    = new Geom_Plane(P, V);
      occ::handle<GeomAdaptor_Surface> plane = new GeomAdaptor_Surface(pl);

      bool bonvoisin = true, found = false;
      int  NbChangement;
      for (NbChangement = 1; bonvoisin && (!found) && (NbChangement < 5); NbChangement++)
      {
        if (Pos1 != TopAbs_IN)
        {
          bonvoisin = BonVoisin(P, HS1, f1, plane, cured, SolDep(1), SolDep(2), myEFMap, tolapp3d);
        }
        if (Pos2 != TopAbs_IN && bonvoisin)
        {
          bonvoisin = BonVoisin(P, HS2, f2, plane, cured, SolDep(3), SolDep(4), myEFMap, tolapp3d);
        }
        if (bonvoisin)
        {
          f1                                             = HS1->Face();
          f2                                             = HS2->Face();
          Or1                                            = f1.Orientation();
          Or2                                            = f2.Orientation();
          Choix                                          = ChFi3d::NextSide(Or1,
                                   Or2,
                                   Stripe->OrientationOnFace1(),
                                   Stripe->OrientationOnFace2(),
                                   RC);
          const occ::handle<Adaptor3d_Surface>& HSon1new = HS1; // to avoid ambiguity
          const occ::handle<Adaptor3d_Surface>& HSon2new = HS2; // to avoid ambiguity
          I1->Initialize(HSon1new);
          I2->Initialize(HSon2new);
          if (PerformFirstSection(Spine, HGuide, Choix, HS1, HS2, I1, I2, w, SolDep, Pos1, Pos2))
          {
            P1.SetCoord(SolDep(1), SolDep(2));
            P2.SetCoord(SolDep(3), SolDep(4));
            First = w;
            found = true;
          }
        }
      }
      if (found)
      {
        return;
      }
    }
  }
  Spine->SetErrorStatus(ChFiDS_StartsolFailure);
  throw Standard_Failure("StartSol echec");
}

//=================================================================================================

static void ChFi3d_BuildPlane(TopOpeBRepDS_DataStructure&         DStr,
                              occ::handle<BRepAdaptor_Surface>&   HS,
                              gp_Pnt2d&                           pons,
                              const occ::handle<ChFiDS_SurfData>& SD,
                              const bool                          isfirst,
                              const int                           ons)
{
  const TopoDS_Face F = TopoDS::Face(DStr.Shape(SD->Index(ons)));
  if (F.IsNull())
  {
    return;
  }

  if (SD->Vertex(isfirst, ons).IsOnArc())
  {
    double                          u, v;
    const occ::handle<Geom2d_Curve> Hc =
      BRep_Tool::CurveOnSurface(SD->Vertex(isfirst, ons).Arc(), F, u, v);
    Hc->Value(SD->Vertex(isfirst, ons).ParameterOnArc()).Coord(u, v);
    BRepLProp_SLProps theProp(*HS, u, v, 1, 1.e-12);
    if (theProp.IsNormalDefined())
    {
      const occ::handle<Geom_Plane> Pln  = new Geom_Plane(theProp.Value(), theProp.Normal());
      TopoDS_Face                   NewF = BRepLib_MakeFace(Pln, Precision::Confusion());
      NewF.Orientation(F.Orientation());
      pons.SetCoord(0., 0.);
      HS->Initialize(NewF);
      return; // everything is good !
    }
  }
  throw Standard_Failure("ChFi3d_BuildPlane : echec .");
}

//=======================================================================
// function : StartSol
// purpose  : If the commonpoint is not OnArc the input face
//           is returned and 2D point is updated,
//           if it is OnArc
//              if it is detached  the input face
//              is returned and 2D point is updated,
//              otherwise
//                 either there is a neighbor tangent face and it is returned
//                         with recalculated 2D point
//                 or if there is no face
//                         if the reference arc is Vref (extremity of the spine)
//                            this is the end and the input face is returned
//                         otherwise this is an obstacle and HC is updated.
//=======================================================================

bool ChFi3d_Builder::StartSol(
  const occ::handle<ChFiDS_Spine>&    Spine,
  occ::handle<BRepAdaptor_Surface>&   HS,   // New face
  gp_Pnt2d&                           pons, // " Localization
  occ::handle<BRepAdaptor_Curve2d>&   HC,   // Representation of the obstacle
  double&                             W,
  const occ::handle<ChFiDS_SurfData>& SD,
  const bool                          isfirst,
  const int                           ons,
  occ::handle<BRepAdaptor_Surface>&   HSref, // The other representation
  occ::handle<BRepAdaptor_Curve2d>&   HCref, // of the obstacle
  bool&                               RecP,
  bool&                               RecS,
  bool&                               RecRst,
  bool&                               c1obstacle,
  occ::handle<BRepAdaptor_Surface>&   HSBis, // Face of support
  gp_Pnt2d&                           PBis,  // and its point
  const bool                          decroch,
  const TopoDS_Vertex&                Vref) const
{
  RecP       = false;
  RecS       = false;
  RecRst     = false;
  c1obstacle = false;
  TopoDS_Face               Fv;
  occ::handle<Geom2d_Curve> aPCurve;

  const TopOpeBRepDS_DataStructure& DStr = myDS->ChangeDS();
  TopoDS_Face                       Fref = !HSref.IsNull() ? HSref->Face() : TopoDS_Face();
  TopoDS_Face                       F    = TopoDS::Face(DStr.Shape(SD->Index(ons)));
  if (F.IsNull())
  {
    return false;
  }

  const ChFiDS_CommonPoint& aCommonPoint = SD->Vertex(isfirst, ons);
  HSBis.Nullify();

  if (aCommonPoint.IsOnArc())
  {
    const int                 notons = ons == 1 ? 2 : 1;
    const ChFiDS_CommonPoint& CPbis  = SD->Vertex(isfirst, notons);
    if (CPbis.IsOnArc())
    { // It is checked if it is not the extension zone
      // In case aCommonPoint is not at the end of surfdata and it is not necessary to take it into
      // account except for separate cases (ie pointus) ... ts and tns were earlier
      // aCommonPoint.Parameter() and CPbis.Parameter, but sometimes they had no values.
      const double ts  = SD->Interference(ons).Parameter(isfirst);
      const double tns = SD->Interference(notons).Parameter(isfirst);
      // Arbitrary test (to precise)
      const bool isExtend = isfirst ? (ts - tns > 100 * tolesp) : (tns - ts > 100 * tolesp);
      if (isExtend && !aCommonPoint.Point().IsEqual(CPbis.Point(), 0))
      {
        // THE SIDE RAN OFF ITS FACE ONTO A WALL (a face beyond not tangent to it) while the other
        // side goes on over a tangent edge to a face other than the wall: in either mode the side
        // walks on its face extended and is cut by the wall afterwards (ChFi3d_LayOnBeyond), the
        // surface data walked so far too. Where the other side reaches the wall itself the end is
        // laid on the wall at the corner (PerformOneCorner). Reported behaviour: an edge of a plate
        // rounded R2 between the feet of two bosses rounded R0.5, the side on the plate passing the
        // wall of a boss before the side on top reaches the torus of the foot, is ended on the top
        // surface data, and no line of the stripe meets the torus.
        {
          const TopoDS_Edge anArcE   = aCommonPoint.Arc();
          const double      anOnArcW = aCommonPoint.ParameterOnArc();
          TopoDS_Face       aWall;
          if (myEFMap.Contains(anArcE))
          {
            for (NCollection_List<TopoDS_Shape>::Iterator aBy(myEFMap(anArcE)); aBy.More();
                 aBy.Next())
            {
              if (!aBy.Value().IsSame(F))
              {
                aWall = TopoDS::Face(aBy.Value());
              }
            }
          }
          const occ::handle<Geom2d_Curve> anOnF           = SD->Interference(ons).PCurveOnFace();
          bool                            anOtherPassesOn = false;
          const TopoDS_Face               anOtherF   = TopoDS::Face(DStr.Shape(SD->Index(notons)));
          const TopoDS_Edge               anOtherArc = CPbis.Arc();
          if (myEFMap.Contains(anOtherArc))
          {
            for (NCollection_List<TopoDS_Shape>::Iterator aBy(myEFMap(anOtherArc)); aBy.More();
                 aBy.Next())
            {
              const TopoDS_Face aNext = TopoDS::Face(aBy.Value());
              if (!aNext.IsSame(anOtherF) && !aNext.IsSame(aWall)
                  && ChFi3d::IsTangentFaces(anOtherArc, anOtherF, aNext))
              {
                anOtherPassesOn = true;
              }
            }
          }
          // or into an obstacle it is kept on its surface past (ChFi3d_KeepSurface): an edge of a
          // plate rounded R3 between feet of bosses R2, the side on top passing the plate's side at
          // 60 deg on the torus of the foot before it reaches the wall
          if (!anOtherPassesOn && OverflowOf(Spine) == ChFi3d_KeepSurface
              && ChFi3d_RunsIntoObstacle(myEFMap, CPbis, anOtherF, Vref, myOverflowed))
          {
            anOtherPassesOn = true;
          }
          if (myRunOff == ChFi3d_RunOff::OntoTheFaceExtended && anOtherPassesOn && !aWall.IsNull()
              && !anOnF.IsNull() && !ChFi3d::IsTangentFaces(anArcE, F, aWall))
          {
            const TopoDS_Face anExtended = ChFi3d_ExtendedFace(F);
            if (!anExtended.IsNull())
            {
              // the point it ran off at, copied before the surface data holds the walked one
              myOverflowed.Append(
                ChFi3d_Overflowed{anExtended, F, aWall, anArcE, aCommonPoint, Spine});
              const int anI = myDS->ChangeDS().AddShape(anExtended);
              if (ons == 1)
              {
                SD->ChangeIndexOfS1(anI);
              }
              else
              {
                SD->ChangeIndexOfS2(anI);
              }
              // the side's contact walked on past where it ran off: the surface data holds it there
              SD->ChangeInterference(ons).SetParameter(tns, isfirst);
              const gp_Pnt2d     anUVs = SD->Interference(ons).PCurveOnSurf()->Value(tns);
              ChFiDS_CommonPoint aPlain;
              aPlain.Reset();
              aPlain.SetPoint(DStr.Surface(SD->Surf()).Surface()->Value(anUVs.X(), anUVs.Y()));
              aPlain.SetParameter(tns);
              aPlain.SetTolerance(aCommonPoint.Tolerance());
              SD->ChangeVertex(isfirst, ons) = aPlain;
              HS->Initialize(anExtended);
              pons = ChFi3d_InPeriodOf(anExtended, anOnF->Value(tns));
              W    = anOnArcW;
              RecS = false;
              return true;
            }
          }
        }
        //  the state is preserved and False is returned (extension by the expected plane).
        aPCurve = SD->Interference(ons).PCurveOnFace();
        if (aPCurve.IsNull())
        {
          return false;
        }
        HS->Initialize(F);
        // The 2nd point is given by its trace on the support surface
        RecS = false;
        pons = aPCurve->Value(tns);
        return false;
      }
    }
  }

  if (aCommonPoint.IsVertex() && !HC.IsNull() && !decroch)
  {
    // The edge is changed, the parameter is updated and
    // eventually the support face and(or) the reference face.
    const TopoDS_Vertex VCP = aCommonPoint.Vertex();
    const TopoDS_Edge   EHC = HC->Edge();
    if (VCP.IsNull() || EHC.IsNull() || Fref.IsNull() || HSref.IsNull() || HCref.IsNull())
    {
      return false;
    }
    // One starts by searching in Fref another edge referencing VCP.
    TopoDS_Edge newedge;
    TopoDS_Edge edgereg;
    TopoDS_Face facereg;
    TopoDS_Face bidface = Fref;
    bidface.Orientation(TopAbs_FORWARD);
    for (TopExp_Explorer ex1(bidface, TopAbs_EDGE); ex1.More(); ex1.Next())
    {
      const TopoDS_Edge& cured = TopoDS::Edge(ex1.Current());
      bool               found = false;
      if (!cured.IsSame(EHC))
      {
        for (TopExp_Explorer ex2(cured, TopAbs_VERTEX); ex2.More() && !found; ex2.Next())
        {
          if (ex2.Current().IsSame(VCP))
          {
            if (IsG1(myEFMap, cured, Fref, Fv))
            {
              edgereg = cured;
              facereg = Fv;
            }
            else
            {
              found = true;
            }
          }
        }
      }
      if (found)
      {
        newedge = cured;
        break;
      }
    }
    if (newedge.IsNull())
    {
      // It is checked if EHC is not a closed edge.
      TopoDS_Vertex V1, V2;
      TopExp::Vertices(EHC, V1, V2);
      if (V1.IsSame(V2))
      {
        newedge                              = EHC;
        const double                     w1  = BRep_Tool::Parameter(V1, EHC);
        const double                     w2  = BRep_Tool::Parameter(V2, EHC);
        const ChFiDS_FaceInterference&   fi  = SD->Interference(ons);
        const occ::handle<Geom2d_Curve>& pcf = fi.PCurveOnFace();
        const double                     ww  = fi.Parameter(isfirst);
        const gp_Pnt2d pww = pcf.IsNull() ? SD->Get2dPoints(isfirst, ons) : pcf->Value(ww);
        const gp_Pnt2d p1  = HC->Value(w1);
        const gp_Pnt2d p2  = HC->Value(w2);

        if (p1.Distance(pww) > p2.Distance(pww))
        {
          W    = w1;
          pons = p1;
        }
        else
        {
          W    = w2;
          pons = p2;
        }
        RecP       = true;
        c1obstacle = true;
        return true;
      }
      else if (!edgereg.IsNull())
      {
        // the reference edge and face are changed.
        Fref = facereg;
        HSref->Initialize(Fref);
        for (TopExp_Explorer ex1(facereg, TopAbs_EDGE); ex1.More() && newedge.IsNull(); ex1.Next())
        {
          const TopoDS_Edge& cured = TopoDS::Edge(ex1.Current());
          if (!cured.IsSame(edgereg))
          {
            for (TopExp_Explorer ex2(cured, TopAbs_VERTEX); ex2.More(); ex2.Next())
            {
              if (ex2.Current().IsSame(VCP))
              {
                if (!IsG1(myEFMap, cured, Fref, Fv))
                {
                  newedge = cured;
                }
              }
            }
          }
        }
      }
    }
    // it is necessary to find the new support face of the fillet :
    // connected to FRef along the newedge.
    if (newedge.IsNull())
    {
      throw Standard_Failure("StartSol : chain is not possible, new obstacle not found");
    }
    if (IsG1(myEFMap, newedge, Fref, Fv))
    {
      throw Standard_Failure("StartSol : chain is not possible, config non processed");
    }
    else if (Fv.IsNull())
    {
      throw Standard_Failure("StartSol : chain is not possible, new obstacle not found");
    }
    else
    {
      const occ::handle<Geom2d_Curve> aRefPCurve = getCurveOnSurface(newedge, Fref);
      if (aRefPCurve.IsNull())
      {
        return false;
      }

      TopoDS_Face newface = Fv;
      newface.Orientation(TopAbs_FORWARD);
      for (TopExp_Explorer ex(newface, TopAbs_EDGE); ex.More(); ex.Next())
      {
        if (ex.Current().IsSame(newedge))
        {
          newedge = TopoDS::Edge(ex.Current());
          break;
        }
      }
      const occ::handle<Geom2d_Curve> aNewPCurve = getCurveOnSurface(newedge, Fv);
      if (aNewPCurve.IsNull())
      {
        return false;
      }
      HS->Initialize(Fv);
      W = BRep_Tool::Parameter(VCP, newedge);
      HCref->Initialize(newedge, Fref);
      HC->Initialize(newedge, Fv);
      pons = HC->Value(W);
    }
    RecP       = true;
    c1obstacle = true;
    return true;
  } // End of Case Vertex && Obstacle
  else if (aCommonPoint.IsOnArc() && !HC.IsNull() && !decroch)
  {
    // Nothing is changed, the parameter is only updated.
    W          = aCommonPoint.ParameterOnArc();
    c1obstacle = true;
    return true;
  }

  HC.Nullify();

  if (aCommonPoint.IsOnArc())
  {
    const TopoDS_Edge& anArcEdge = aCommonPoint.Arc();
    if (anArcEdge.IsNull())
    {
      return false;
    }

    // Lambda to avoid code duplication.
    // Attempts to set HS, W, aPCurve and pons to default return values.
    auto prepareDefaultReturn = [&]() -> bool {
      aPCurve = getCurveOnSurface(anArcEdge, F);
      if (aPCurve.IsNull())
      {
        return false;
      }
      HS->Initialize(F);
      W    = aCommonPoint.ParameterOnArc();
      pons = aPCurve->Value(W);
      return true;
    };

    if (decroch)
    {
      if (Fref.IsNull())
      {
        prepareDefaultReturn();
        return false;
      }
      aPCurve = getCurveOnSurface(anArcEdge, Fref);
      if (aPCurve.IsNull())
      {
        prepareDefaultReturn();
        return false;
      }
      HS->Initialize(Fref);
      W    = aCommonPoint.ParameterOnArc();
      pons = aPCurve->Value(W);
      RecS = true;
      return true;
    }

    if (SearchFace(Spine, aCommonPoint, F, Fv))
    {
      if (Fv.IsNull())
      {
        prepareDefaultReturn();
        return false;
      }
      HS->Initialize(Fv);
      RecS = true;
      if (aCommonPoint.IsVertex())
      {
        // One goes directly by the Vertex
        // And it is checked that there are no other candidates
        TopoDS_Face aux;
        const int   Nb = SearchFaceOnV(aCommonPoint, F, myVEMap, myEFMap, Fv, aux);

        pons = BRep_Tool::Parameters(aCommonPoint.Vertex(), Fv);
        HS->Initialize(Fv);
        if (Nb >= 2)
        {
          HSBis = new BRepAdaptor_Surface(aux);
          PBis  = BRep_Tool::Parameters(aCommonPoint.Vertex(), aux);
        }
        return true;
      }
      // otherwise one passes by the arc...
      if (!Fv.IsSame(F))
      {
        Fv.Orientation(TopAbs_FORWARD);
        TopoDS_Edge newedge;
        for (TopExp_Explorer ex(Fv, TopAbs_EDGE); ex.More(); ex.Next())
        {
          if (ex.Current().IsSame(anArcEdge))
          {
            newedge = TopoDS::Edge(ex.Current());
            break;
          }
        }
        //  In cas of Tangent output, the current face becomes the support face
        if (isTangentToArc(aCommonPoint, 0.1))
        {
          aPCurve = getCurveOnSurface(aCommonPoint.Arc(), F);
          if (aPCurve.IsNull())
          {
            prepareDefaultReturn();
            return false;
          }
          HSBis = new BRepAdaptor_Surface(F);
          PBis  = aPCurve->Value(aCommonPoint.ParameterOnArc());
        }

        if (newedge.IsNull())
        {
          prepareDefaultReturn();
          return false;
        }
        aPCurve = getCurveOnSurface(newedge, Fv);
      }
      else
      {
        TopoDS_Edge newedge = anArcEdge;
        newedge.Reverse();
        Fv.Orientation(TopAbs_FORWARD);
        aPCurve = getCurveOnSurface(newedge, Fv);
      }
      if (aPCurve.IsNull())
      {
        prepareDefaultReturn();
        return false;
      }
      pons = aPCurve->Value(aCommonPoint.ParameterOnArc());
      return true;
    }
    else if (!Fv.IsNull())
    {
      c1obstacle = true;
      if (!Vref.IsNull())
      {
        for (TopExp_Explorer ex(anArcEdge, TopAbs_VERTEX); ex.More(); ex.Next())
        {
          if (ex.Current().IsSame(Vref))
          {
            c1obstacle = false;
            break;
          }
        }
        // an end that runs out along an edge rolls on that edge to the vertex: the arc through the
        // vertex into the face it runs out along stays the obstacle
        if (!c1obstacle && Fv.IsSame(RunOutSide(Spine, isfirst)))
        {
          c1obstacle = true;
        }
      }
      if (c1obstacle && OverflowOf(Spine) == ChFi3d_KeepSurface)
      {
        // the blend keeps touching the surface of its face past the edge: it walks on the face laid
        // on the surface extended, and is cut where it meets the face beyond when the walk is done
        const TopoDS_Face anExtended = ChFi3d_ExtendedFace(F);
        aPCurve                      = getCurveOnSurface(anArcEdge, F);
        if (!anExtended.IsNull() && !aPCurve.IsNull())
        {
          c1obstacle = false;
          myOverflowed.Append(
            ChFi3d_Overflowed{anExtended, F, Fv, anArcEdge, ChFiDS_CommonPoint(), Spine});
          HS->Initialize(anExtended);
          W    = aCommonPoint.ParameterOnArc();
          pons = ChFi3d_InPeriodOf(anExtended, aPCurve->Value(W));
          // the end of the section before is a solution on the surface extended, inside its domain:
          // there is no edge of the face extended to reframe it onto, and the walk asked to reframe it
          // failed ("Path failed") over the bite of a lip the blend runs off and comes back from
          RecS = false;
          return true;
        }
      }
      if (c1obstacle)
      {
        if (HSref.IsNull() || HCref.IsNull())
        {
          prepareDefaultReturn();
          return false;
        }
        HS->Initialize(Fv);
        HSref->Initialize(F);
        W  = aCommonPoint.ParameterOnArc();
        HC = new BRepAdaptor_Curve2d();
        TopoDS_Edge newedge;
        TopoDS_Face newface = Fv;
        newface.Orientation(TopAbs_FORWARD);
        for (TopExp_Explorer ex(newface, TopAbs_EDGE); ex.More(); ex.Next())
        {
          if (ex.Current().IsSame(anArcEdge))
          {
            newedge = TopoDS::Edge(ex.Current());
            break;
          }
        }

        if (!newedge.IsNull())
        {
          HC->Initialize(newedge, Fv);
          pons = HC->Value(W);
          HCref->Initialize(anArcEdge, F);
          if (aCommonPoint.IsVertex())
          {
            RecP = true;
          }
          else
          {
            RecRst = true;
          }
          return true;
        }
        else
        {
          prepareDefaultReturn();
          return false;
        }
      }
      else
      {
        prepareDefaultReturn();
        return false;
      }
    }
    else
    {
      // there is no neighbor face, the state is preserved and False is returned.
      prepareDefaultReturn();
      return false;
    }
  }
  else
  {
    HS->Initialize(F);
    const ChFiDS_FaceInterference& FI = SD->Interference(ons);
    if (FI.PCurveOnFace().IsNull())
    {
      pons = SD->Get2dPoints(isfirst, ons);
    }
    else
    {
      pons = FI.PCurveOnFace()->Value(FI.Parameter(isfirst));
    }
  }
  return true;
}

//! Where two pieces of a stripe both roll on side theSide on the same edge of an obstacle and
//! meet on that edge, their common point is inside the stretch of the edge they eat: it is made a
//! point of no arc on both, so the edge is cut only where the stretch ends.
static void ChFi3d_InsideTheEdgeRolledOn(const TopOpeBRepDS_DataStructure&   theDS,
                                         const occ::handle<ChFiDS_SurfData>& theCur,
                                         const occ::handle<ChFiDS_SurfData>& theNext,
                                         ChFiDS_CommonPoint&                 theLast,
                                         ChFiDS_CommonPoint&                 theFirst,
                                         const int                           theSide)
{
  const bool onCurves = theSide == 1 ? theCur->IsOnCurve1() && theNext->IsOnCurve1()
                                     : theCur->IsOnCurve2() && theNext->IsOnCurve2();
  if (!onCurves || !theLast.IsOnArc() || !theFirst.IsOnArc() || theLast.IsVertex()
      || theFirst.IsVertex())
  {
    return;
  }
  const int aCur  = theSide == 1 ? theCur->IndexOfC1() : theCur->IndexOfC2();
  const int aNext = theSide == 1 ? theNext->IndexOfC1() : theNext->IndexOfC2();
  if (aCur != aNext || !theLast.Arc().IsSame(theDS.Shape(aCur))
      || !theFirst.Arc().IsSame(theDS.Shape(aCur)))
  {
    return;
  }
  // Reset keeps the point, the parameter on the spine and the vector; the tolerance is set anew
  // by the caller from the boxes of both pieces
  for (ChFiDS_CommonPoint* aPoint : {&theLast, &theFirst})
  {
    const double aTol = aPoint->Tolerance();
    aPoint->Reset();
    aPoint->SetTolerance(aTol);
  }
}

//=================================================================================================

//! The face a rounding of theSpine runs out along at theEnd, the vertex of its end, its supports
//! theOn and theOther there: a face that is no support, meeting a support tangent along an edge
//! through theEnd; the tangency read off the geometry, a seam of a cylinder and a plane tangent to
//! it is flagged C0. Null when there is none.
static TopoDS_Face ChFi3d_TangentAtTheEnd(const ChFiDS_Map&    theEFMap,
                                          const TopoDS_Vertex& theEnd,
                                          const TopoDS_Face&   theOn,
                                          const TopoDS_Face&   theOther)
{
  for (const TopoDS_Face& aSupport : {theOn, theOther})
  {
    for (TopExp_Explorer anExp(aSupport, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
      if (!theEFMap.Contains(anEdge))
      {
        continue;
      }
      bool aThroughEnd = false;
      for (TopExp_Explorer aVx(anEdge, TopAbs_VERTEX); aVx.More() && !aThroughEnd; aVx.Next())
      {
        aThroughEnd = aVx.Current().IsSame(theEnd);
      }
      if (!aThroughEnd)
      {
        continue;
      }
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(theEFMap(anEdge)); anIt.More();
           anIt.Next())
      {
        const TopoDS_Face aFace = TopoDS::Face(anIt.Value());
        if (!aFace.IsSame(theOn) && !aFace.IsSame(theOther)
            && ChFi3d::IsTangentFaces(anEdge, aSupport, aFace))
        {
          return aFace;
        }
      }
    }
  }
  return TopoDS_Face();
}

//! The outward normal of theFace at theVertex, or a null vector where it is not defined there.
static gp_Vec ChFi3d_OutwardAt(const TopoDS_Face& theFace, const TopoDS_Vertex& theVertex)
{
  const gp_Pnt2d      aUV = BRep_Tool::Parameters(theVertex, theFace);
  BRepAdaptor_Surface aSurface(theFace);
  BRepLProp_SLProps   aProps(aSurface, aUV.X(), aUV.Y(), 1, Precision::Confusion());
  if (!aProps.IsNormalDefined())
  {
    return gp_Vec();
  }
  gp_Vec aNormal(aProps.Normal());
  if (theFace.Orientation() == TopAbs_REVERSED)
  {
    aNormal.Reverse();
  }
  return aNormal;
}

//! Whether the piece theSD ends at its first or last section, on its side theOnS, on the seam of
//! the face of that side in theDS.
static bool ChFi3d_StopsOnASeam(const TopOpeBRepDS_DataStructure&   theDS,
                                const occ::handle<ChFiDS_SurfData>& theSD,
                                const bool                          theIsFirst,
                                const int                           theOnS)
{
  const ChFiDS_CommonPoint& aPoint = theSD->Vertex(theIsFirst, theOnS);
  const int                 aFace  = theSD->Index(theOnS);
  return aPoint.IsOnArc() && aFace > 0 && theDS.Shape(aFace).ShapeType() == TopAbs_FACE
         && BRep_Tool::IsClosed(aPoint.Arc(), TopoDS::Face(theDS.Shape(aFace)));
}

//! Whether theEdge bounds theFace (false for a null face).
static bool ChFi3d_EdgeOfFace(const TopoDS_Edge& theEdge, const TopoDS_Face& theFace)
{
  if (theFace.IsNull() || theEdge.IsNull())
  {
    return false;
  }
  for (TopExp_Explorer anExp(theFace, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    if (anExp.Current().IsSame(theEdge))
    {
      return true;
    }
  }
  return false;
}

//! The edge theSide shares with theFace through theVertex, or a null edge.
static TopoDS_Edge ChFi3d_EdgeOfBoth(const ChFiDS_Map&    theEFMap,
                                     const TopoDS_Face&   theSide,
                                     const TopoDS_Face&   theFace,
                                     const TopoDS_Vertex& theVertex)
{
  for (TopExp_Explorer anExp(theSide, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    bool aThrough = false;
    for (TopExp_Explorer aVx(anExp.Current(), TopAbs_VERTEX); aVx.More() && !aThrough; aVx.Next())
    {
      aThrough = aVx.Current().IsSame(theVertex);
    }
    if (!aThrough || !theEFMap.Contains(anExp.Current()))
    {
      continue;
    }
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theEFMap(anExp.Current())); anIt.More();
         anIt.Next())
    {
      if (anIt.Value().IsSame(theFace))
      {
        return TopoDS::Edge(anExp.Current());
      }
    }
  }
  return TopoDS_Edge();
}

//! The face a rounding of theRadius along theSpineEdge between theOn and theOther overflows at
//! theEnd, past a face slanted to one support: the spine edge is concave (the foot of a boss);
//! theEnd stands on three faces, the third neither support; the ball touching both supports at
//! theEnd touches one of them past the plane of the third face by more than theReach and the other
//! on it within theReach; the edge of that support and the third face is convex, the edge the ball
//! rolls on. The overshoot is R cos a for a side at a to the wall of a boss, 0 on the wall. Null
//! when there is none: a convex spine edge, or a concave edge of the side, ends there.
static TopoDS_Face ChFi3d_SlantedAtTheEnd(const ChFiDS_Map&    theEFMap,
                                          const ChFiDS_Map&    theVFMap,
                                          const TopoDS_Edge&   theSpineEdge,
                                          const TopoDS_Vertex& theEnd,
                                          const TopoDS_Face&   theOn,
                                          const TopoDS_Face&   theOther,
                                          const double         theRadius,
                                          const double         theReach)
{
  if (!theVFMap.Contains(theEnd)
      || ChFi3d::DefineConnectType(theSpineEdge, theOn, theOther, Precision::Angular(), false)
           != ChFiDS_Concave)
  {
    return TopoDS_Face();
  }
  // the faces of the vertex: the map lists a face once for each of its edges through it
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(theVFMap(theEnd)); anIt.More(); anIt.Next())
  {
    aFaces.Add(anIt.Value());
  }
  TopoDS_Face aSide;
  for (int i = 1; i <= aFaces.Extent(); ++i)
  {
    if (!aFaces(i).IsSame(theOn) && !aFaces(i).IsSame(theOther))
    {
      aSide = TopoDS::Face(aFaces(i));
    }
  }
  if (aFaces.Extent() != 3 || aSide.IsNull())
  {
    return TopoDS_Face();
  }
  const gp_Vec aN1 = ChFi3d_OutwardAt(theOn, theEnd);
  const gp_Vec aN2 = ChFi3d_OutwardAt(theOther, theEnd);
  const gp_Vec aNs = ChFi3d_OutwardAt(aSide, theEnd);
  if (aNs.SquareMagnitude() < 0.5 || aN1.SquareMagnitude() < 0.5 || aN2.SquareMagnitude() < 0.5
      || 1.0 + aN1.Dot(aN2) < Precision::Angular())
  {
    return TopoDS_Face();
  }
  // the centre of the ball touching both supports at the vertex, and its points of contact
  const gp_Vec aCentre  = (aN1 + aN2) * (theRadius / (1.0 + aN1.Dot(aN2)));
  const double aPastOn  = aNs.Dot(aCentre - aN1 * theRadius);
  const double aPastOth = aNs.Dot(aCentre - aN2 * theRadius);
  TopoDS_Face  aPast;
  if (aPastOn > theReach && std::abs(aPastOth) <= theReach)
  {
    aPast = theOn;
  }
  else if (aPastOth > theReach && std::abs(aPastOn) <= theReach)
  {
    aPast = theOther;
  }
  if (aPast.IsNull())
  {
    return TopoDS_Face();
  }
  const TopoDS_Edge aRolled = ChFi3d_EdgeOfBoth(theEFMap, aSide, aPast, theEnd);
  return !aRolled.IsNull()
             && ChFi3d::DefineConnectType(aRolled, aSide, aPast, Precision::Angular(), false)
                  == ChFiDS_Convex
           ? aSide
           : TopoDS_Face();
}

namespace
{
//! The sine of the angle between a side and the support it meets along an edge through the end of
//! a rounding under which the end runs out to a point: the end section at the vertex is sqrt 2 R
//! sin a wide, pinched below 5e-3 R (BRepBlend_SurfRstConstRad) for sin a under 3.5e-3, some
//! 0.2 deg; a side at 5 deg is cut at its fold.
constexpr double PINCHED_AT_THE_VERTEX = 3.5e-3;
} // namespace

TopoDS_Face ChFi3d_Builder::RunOutSide(const occ::handle<ChFiDS_Spine>& theSpine,
                                       const bool                       theIsFirst) const
{
  // the run-out is walked for a rounding of one radius: BRepBlend_SurfRstEvolRad has no pinch, a
  // radius that varies is cut by the face. A corner set back is no reason to stop: the end of a
  // run-out is no corner of three, and the roots of a boss rounded so hold the volume of the plain
  // rounding to the last digit
  const occ::handle<ChFiDS_FilSpine> aFillet = occ::down_cast<ChFiDS_FilSpine>(theSpine);
  // a fillet of two legs rolls on no edge: its end is cut by the face, as that of a varying radius
  if (aFillet.IsNull() || !aFillet->IsConstant() || aFillet->SecondLeg() > 0.0
      || theSpine->IsPeriodic() || OverflowOf(theSpine) != ChFi3d_KeepEdge
      || theSpine->IsStoppedExtremity(theIsFirst) || theSpine->NbEdges() < 1)
  {
    return TopoDS_Face();
  }
  const TopoDS_Vertex anEnd = theIsFirst ? theSpine->FirstVertex() : theSpine->LastVertex();
  if (anEnd.IsNull())
  {
    return TopoDS_Face();
  }
  if (myRunOutSides.IsBound(anEnd))
  {
    return TopoDS::Face(myRunOutSides(anEnd));
  }
  TopoDS_Face aSide;
  // the supports are those of the edge of the spine at that end
  const TopoDS_Edge& anEdge  = theSpine->Edges(theIsFirst ? 1 : theSpine->NbEdges());
  bool               aShared = false;
  // another spine through the vertex makes it a corner, not an end that runs out
  for (NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator anIt(myListStripe);
       anIt.More() && !aShared;
       anIt.Next())
  {
    const occ::handle<ChFiDS_Spine>& anOther = anIt.Value()->Spine();
    if (anOther.IsNull() || anOther == theSpine)
    {
      continue;
    }
    for (int i = 1; i <= anOther->NbEdges() && !aShared; ++i)
    {
      for (TopExp_Explorer aVx(anOther->Edges(i), TopAbs_VERTEX); aVx.More(); aVx.Next())
      {
        aShared = aShared || aVx.Current().IsSame(anEnd);
      }
    }
  }
  if (!aShared && myEFMap.Contains(anEdge) && myEFMap(anEdge).Extent() == 2)
  {
    const TopoDS_Face aFirst = TopoDS::Face(myEFMap(anEdge).First());
    const TopoDS_Face aLast  = TopoDS::Face(myEFMap(anEdge).Last());
    aSide                    = ChFi3d_TangentAtTheEnd(myEFMap, anEnd, aFirst, aLast);
    // where the side and the other support meet concave there is no edge to roll on: the side
    // stands in the way of the rounding and cuts it. The rounding R2 of an edge is that side of the
    // edge next to it across a reentrant corner; rolled on, the next edge at R1.999 took
    // 39.934 mm^3 off where the two edges rounded at once take 40.64 mm^3.
    // The support the side is tangent to is no such one: tangent within some degrees, the edge
    // between them is concave or convex by its lean alone
    for (const TopoDS_Face& aSupport : {aFirst, aLast})
    {
      const TopoDS_Edge aMeet =
        aSide.IsNull() ? TopoDS_Edge() : ChFi3d_EdgeOfBoth(myEFMap, aSide, aSupport, anEnd);
      if (!aMeet.IsNull() && !ChFi3d::IsTangentFaces(aMeet, aSide, aSupport)
          && ChFi3d::DefineConnectType(aMeet, aSide, aSupport, Precision::Angular(), false)
               == ChFiDS_Concave)
      {
        aSide = TopoDS_Face();
      }
    }
    // a side tangent within the angular tolerance of the tangency test (some 6 deg) narrows the
    // end section at the vertex to sqrt 2 R sin a: it pinches to a point only under
    // PINCHED_AT_THE_VERTEX, past that it is cut at its fold like a slanted side
    if (!aSide.IsNull())
    {
      const gp_Vec aNs = ChFi3d_OutwardAt(aSide, anEnd);
      // a normal not defined at the vertex keeps the end running out to a point
      double aSine  = 0.0;
      bool   aKnown = false;
      for (const TopoDS_Face& aSupport : {aFirst, aLast})
      {
        const gp_Vec aN = ChFi3d_OutwardAt(aSupport, anEnd);
        if (aN.SquareMagnitude() > 0.5 && aNs.SquareMagnitude() > 0.5)
        {
          const double aThis = aN.Crossed(aNs).Magnitude();
          aSine              = aKnown ? std::min(aSine, aThis) : aThis;
          aKnown             = true;
        }
      }
      if (aSine > PINCHED_AT_THE_VERTEX)
      {
        myRunOutCuts.Add(anEnd);
      }
    }
    if (aSide.IsNull())
    {
      // past a side slanted to a support the rounding rolls on the edge of the side to the fold
      // where the ball touches the side, and is cut by it there
      aSide = ChFi3d_SlantedAtTheEnd(myEFMap,
                                     myVFMap,
                                     anEdge,
                                     anEnd,
                                     aFirst,
                                     aLast,
                                     aFillet->Radius(),
                                     10.0 * tolesp);
      if (!aSide.IsNull())
      {
        myRunOutCuts.Add(anEnd);
      }
    }
  }
  myRunOutSides.Bind(anEnd, aSide);
  return aSide;
}

namespace
{
//! How near the vertex at the end of a spine both points of the section at the end of a piece
//! stand for the piece to have run out to that vertex: a rounding rolling on an edge to the vertex
//! where the edge touches the other face comes to a width of 1e-4 there, short of it by the
//! approximation (1e-3 at R2, 2e-4 at R0.5): ten times the largest gap measured. The common points
//! moved to the vertex take the gap they stand at as their tolerance, not this reach.
constexpr double RUN_OUT_REACH = 1.e-2;
} // namespace

//! Whether the piece theSD ran out to theEnd at its first or last section: both points of that
//! section stand at the vertex, the width gone, so the walk past it has nothing to walk.
static bool ChFi3d_RanOutAt(const occ::handle<ChFiDS_SurfData>& theSD,
                            const bool                          theIsFirst,
                            const TopoDS_Vertex&                theEnd)
{
  if (theSD.IsNull() || theEnd.IsNull())
  {
    return false;
  }
  const gp_Pnt anEnd = BRep_Tool::Pnt(theEnd);
  return theSD->Vertex(theIsFirst, 1).Point().Distance(anEnd) < RUN_OUT_REACH
         && theSD->Vertex(theIsFirst, 2).Point().Distance(anEnd) < RUN_OUT_REACH;
}

bool ChFi3d_Builder::RanOutAlongTheEdge(const occ::handle<ChFiDS_Stripe>& theStripe,
                                        const bool                        theIsFirst) const
{
  if (theStripe.IsNull() || theStripe->SetOfSurfData().IsNull()
      || theStripe->SetOfSurfData()->Sequence().IsEmpty()
      || RunOutSide(theStripe->Spine(), theIsFirst).IsNull())
  {
    return false;
  }
  const occ::handle<ChFiDS_Spine>& aSpine = theStripe->Spine();
  return ChFi3d_RanOutAt(theIsFirst ? theStripe->SetOfSurfData()->Sequence().First()
                                    : theStripe->SetOfSurfData()->Sequence().Last(),
                         theIsFirst,
                         theIsFirst ? aSpine->FirstVertex() : aSpine->LastVertex());
}

bool ChFi3d_Builder::SearchFace(const occ::handle<ChFiDS_Spine>& Spine,
                                const ChFiDS_CommonPoint&        Pc,
                                const TopoDS_Face&               FRef,
                                TopoDS_Face&                     FVoi) const
{
  bool Trouve = false;
  if (!Pc.IsOnArc())
  {
    return false;
  }
  FVoi.Nullify();
  // an arc of a face extended past its edge (ChFi3d_ExtendedFace) borders no face of the shape
  if (!myEFMap.Contains(Pc.Arc()))
  {
    return false;
  }
  TopoDS_Edge E;
  if (Pc.IsVertex())
  {
    // attention it is necessary to analyze all faces that turn around of the vertex
    if (Pc.HasVector())
    { // General processing
      TopoDS_Face Fbis;
      int         nb_faces;
      nb_faces = SearchFaceOnV(Pc, FRef, myVEMap, myEFMap, FVoi, Fbis);
      return (nb_faces > 0);
    }
    else
    { // Processing using the spine
      bool   FindFace = false;
      gp_Pnt Point;
      gp_Vec VecSpine;
      Spine->D1(Pc.Parameter(), Point, VecSpine);

      // It is checked if one leaves from the current face.
      FindFace = IsInput(VecSpine, Pc.Vertex(), FRef);
      if (FindFace)
      {
        VecSpine.Reverse();
        FindFace = IsInput(VecSpine, Pc.Vertex(), FRef);
      }
      // If one does not leave, it is ended
      if (FindFace)
      {
        FVoi = FRef;
        return true;
      }

      // Otherwise one finds the next among shared Faces
      // by a common edge G1
      NCollection_List<TopoDS_Shape>::Iterator ItE, ItF;
      for (ItE.Initialize(myVEMap(Pc.Vertex())); ItE.More() && (!FindFace); ItE.Next())
      {
        E      = TopoDS::Edge(ItE.Value());
        Trouve = false;
        for (ItF.Initialize(myEFMap(E)); //, Trouve=false;           15.11.99 SVV
             ItF.More() && (!Trouve);
             ItF.Next())
        {
          if (TopoDS::Face(ItF.Value()).IsSame(FRef))
          {
            Trouve = true;
          }
        }
        if (Trouve)
        {
          FindFace = IsG1(myEFMap, E, FRef, FVoi);
        }
        if (FindFace)
        {
          FindFace = false;
          if (Spine.IsNull())
          {
            // La Spine peut etre nulle (ThreeCorner)
            return false;
          }

          // It is checked if the selected face actually possesses edges of the spine
          // containing the vertex on its front
          // This processing should go only if the Vertex belongs to the spine
          // This is a single case, for other vertexes it is required to do other things
          Trouve = false;
          for (int IE = 1; //, Trouve=false;                   15.11.99  SVV
               (IE <= Spine->NbEdges()) && (!Trouve);
               IE++)
          {
            E = Spine->Edges(IE);
            if ((TopExp::FirstVertex(E).IsSame(Pc.Vertex()))
                || (TopExp::LastVertex(E).IsSame(Pc.Vertex())))
            {
              for (ItF.Initialize(myEFMap(E)), Trouve = false; ItF.More() && (!Trouve); ItF.Next())
              {
                if (TopoDS::Face(ItF.Value()).IsSame(FVoi))
                {
                  Trouve = true;
                }
              }
            }
          }
          FindFace = Trouve;
        }
      }
    }
  }
  else
  {
    return IsG1(myEFMap, Pc.Arc(), FRef, FVoi);
  }
  return false;
}

//=======================================================================
// function : ChFi3d_SingularExtremity
// purpose  : load the vertex in the DS and calculate the pcurve
//           for an extremity in case of singular freeboundary
//           or periodic and singular at the cut.
//=======================================================================
static void ChFi3d_SingularExtremity(occ::handle<ChFiDS_Stripe>& stripe,
                                     TopOpeBRepDS_DataStructure& DStr,
                                     const TopoDS_Vertex&        Vtx,
                                     const double                tol3d,
                                     const double                tol2d)
{
  occ::handle<ChFiDS_SurfData> Fd;
  double                       tolreached;
  double                       Pardeb, Parfin;
  gp_Pnt2d                     VOnS1, VOnS2;
  occ::handle<Geom_Curve>      C3d;
  occ::handle<Geom2d_Curve>    PCurv;
  TopOpeBRepDS_Curve           Crv;
  // SurfData and its CommonPoints,
  int  Ivtx, Icurv;
  bool isfirst;

  if (stripe->Spine()->IsPeriodic())
  {
    isfirst = true;
    Fd      = stripe->SetOfSurfData()->Sequence().First();
  }
  else
  {
    int sens;
    int num = ChFi3d_IndexOfSurfData(Vtx, stripe, sens);
    Fd      = stripe->SetOfSurfData()->Sequence().Value(num);
    isfirst = (sens == 1);
  }

  const ChFiDS_CommonPoint& CV1 = Fd->Vertex(isfirst, 1);
  const ChFiDS_CommonPoint& CV2 = Fd->Vertex(isfirst, 2);
  // Is it always degenerated ?
  if (CV1.Point().IsEqual(CV2.Point(), 0))
  {
    Ivtx = ChFi3d_IndexPointInDS(CV1, DStr);
    if (isfirst)
    {
      VOnS1 = Fd->InterferenceOnS1().PCurveOnSurf()->Value(Fd->InterferenceOnS1().FirstParameter());
      VOnS2 = Fd->InterferenceOnS2().PCurveOnSurf()->Value(Fd->InterferenceOnS2().FirstParameter());
    }
    else
    {
      VOnS1 = Fd->InterferenceOnS1().PCurveOnSurf()->Value(Fd->InterferenceOnS1().LastParameter());
      VOnS2 = Fd->InterferenceOnS2().PCurveOnSurf()->Value(Fd->InterferenceOnS2().LastParameter());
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
                        tol3d,
                        tol2d,
                        tolreached,
                        0);
    Crv   = TopOpeBRepDS_Curve(C3d, tolreached);
    Icurv = DStr.AddCurve(Crv);

    stripe->SetCurve(Icurv, isfirst);
    stripe->SetParameters(isfirst, Pardeb, Parfin);
    stripe->ChangePCurve(isfirst) = PCurv;
    stripe->SetIndexPoint(Ivtx, isfirst, 1);
    stripe->SetIndexPoint(Ivtx, isfirst, 2);

    if (stripe->Spine()->IsPeriodic())
    {
      // periodic case : The operation is renewed
      // the curve 3d is not shared.
      // 2 degenerated edges coinciding in 3d
      isfirst = false;
      Fd      = stripe->SetOfSurfData()->Sequence().Last();
      VOnS1 = Fd->InterferenceOnS1().PCurveOnSurf()->Value(Fd->InterferenceOnS1().LastParameter());
      VOnS2 = Fd->InterferenceOnS2().PCurveOnSurf()->Value(Fd->InterferenceOnS2().LastParameter());

      ChFi3d_ComputeArete(CV1,
                          VOnS1,
                          CV2,
                          VOnS2,
                          DStr.Surface(Fd->Surf()).Surface(),
                          C3d,
                          PCurv,
                          Pardeb,
                          Parfin,
                          tol3d,
                          tol2d,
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

//=======================================================================
// function : ChFi3d_MakeExtremities
// purpose  : calculate Curves3d and pcurves of extremities in
//           periodic and freeboundary cases.
//=======================================================================
static bool IsFree(const TopoDS_Shape& E, const ChFiDS_Map& EFMap)
{
  if (!EFMap.Contains(E))
  {
    return false;
  }
  NCollection_List<TopoDS_Shape>::Iterator It;
  TopoDS_Shape                             Fref;
  for (It.Initialize(EFMap(E)); It.More(); It.Next())
  {
    if (Fref.IsNull())
    {
      Fref = It.Value();
    }
    else if (!Fref.IsSame(It.Value()))
    {
      return false;
    }
  }
  return true;
}

static void ChFi3d_MakeExtremities(occ::handle<ChFiDS_Stripe>& Stripe,
                                   TopOpeBRepDS_DataStructure& DStr,
                                   const ChFiDS_Map&           EFMap,
                                   const double                tol3d,
                                   const double                tol2d)
{
  occ::handle<ChFiDS_Spine>& sp = Stripe->ChangeSpine();
  double                     Pardeb, Parfin;
  occ::handle<Geom_Curve>    C3d;
  double                     tolreached;
  if (sp->IsPeriodic())
  {
    Bnd_Box                             b1, b2;
    const occ::handle<ChFiDS_SurfData>& SDF = Stripe->SetOfSurfData()->Sequence().First();
    const ChFiDS_CommonPoint&           CV1 = SDF->VertexFirstOnS1();
    const ChFiDS_CommonPoint&           CV2 = SDF->VertexFirstOnS2();
    if (!CV1.Point().IsEqual(CV2.Point(), 0))
    {
      ChFi3d_ComputeArete(
        CV1,
        SDF->InterferenceOnS1().PCurveOnSurf()->Value(SDF->InterferenceOnS1().FirstParameter()),
        CV2,
        SDF->InterferenceOnS2().PCurveOnSurf()->Value(SDF->InterferenceOnS2().FirstParameter()),
        DStr.Surface(SDF->Surf()).Surface(),
        C3d,
        Stripe->ChangeFirstPCurve(),
        Pardeb,
        Parfin,
        tol3d,
        tol2d,
        tolreached,
        0);
      TopOpeBRepDS_Curve Crv(C3d, tolreached);
      Stripe->ChangeFirstCurve(DStr.AddCurve(Crv));
      Stripe->ChangeFirstParameters(Pardeb, Parfin);
      Stripe->ChangeIndexFirstPointOnS1(ChFi3d_IndexPointInDS(SDF->VertexFirstOnS1(), DStr));
      Stripe->ChangeIndexFirstPointOnS2(ChFi3d_IndexPointInDS(SDF->VertexFirstOnS2(), DStr));
      int ICurv = Stripe->FirstCurve();
      Stripe->ChangeLastParameters(Pardeb, Parfin);
      Stripe->ChangeLastCurve(ICurv);
      Stripe->ChangeIndexLastPointOnS1(Stripe->IndexFirstPointOnS1());
      Stripe->ChangeIndexLastPointOnS2(Stripe->IndexFirstPointOnS2());

      const occ::handle<ChFiDS_SurfData>& SDL = Stripe->SetOfSurfData()->Sequence().Last();

      ChFi3d_ComputePCurv(
        C3d,
        SDL->InterferenceOnS1().PCurveOnSurf()->Value(SDL->InterferenceOnS1().LastParameter()),
        SDL->InterferenceOnS2().PCurveOnSurf()->Value(SDL->InterferenceOnS2().LastParameter()),
        Stripe->ChangeLastPCurve(),
        DStr.Surface(SDL->Surf()).Surface(),
        Pardeb,
        Parfin,
        tol3d,
        tolreached);
      double oldtol = DStr.ChangeCurve(ICurv).Tolerance();
      DStr.ChangeCurve(ICurv).Tolerance(std::max(oldtol, tolreached));
      if (CV1.IsOnArc())
      {
        ChFi3d_EnlargeBox(CV1.Arc(), EFMap(CV1.Arc()), CV1.ParameterOnArc(), b1);
      }

      if (CV2.IsOnArc())
      {
        ChFi3d_EnlargeBox(CV2.Arc(), EFMap(CV2.Arc()), CV2.ParameterOnArc(), b2);
      }
      ChFi3d_EnlargeBox(DStr, Stripe, SDF, b1, b2, true);
      ChFi3d_EnlargeBox(DStr, Stripe, SDL, b1, b2, false);
      if (!CV1.IsVertex())
      {
        ChFi3d_SetPointTolerance(DStr, b1, Stripe->IndexFirstPointOnS1());
      }
      if (!CV2.IsVertex())
      {
        ChFi3d_SetPointTolerance(DStr, b2, Stripe->IndexFirstPointOnS2());
      }
    }
    else
    {
      // Case of the single extremity
      if (CV1.IsVertex())
      {
        ChFi3d_SingularExtremity(Stripe, DStr, CV1.Vertex(), tol3d, tol2d);
      }
#ifdef CHFI3D_DEB
      else
      {
        std::cout << "MakeExtremities : Singularity out of Vertex !!" << std::endl;
      }
#endif
    }
    return;
  }

  const occ::handle<ChFiDS_SurfData>& SDdeb = Stripe->SetOfSurfData()->Sequence().First();

  const ChFiDS_CommonPoint& cpdeb1  = SDdeb->VertexFirstOnS1();
  const ChFiDS_CommonPoint& cpdeb2  = SDdeb->VertexFirstOnS2();
  bool                      freedeb = sp->FirstStatus() == ChFiDS_FreeBoundary;
  if (!freedeb && cpdeb1.IsOnArc() && cpdeb2.IsOnArc())
  {
    freedeb = (IsFree(cpdeb1.Arc(), EFMap) && IsFree(cpdeb2.Arc(), EFMap));
  }
  if (freedeb)
  {
    sp->SetFirstStatus(ChFiDS_FreeBoundary);
    Bnd_Box b1, b2;
    if (!cpdeb1.Point().IsEqual(cpdeb2.Point(), 0))
    {
      bool     plane;
      gp_Pnt2d UV1, UV2;
      UV1 =
        SDdeb->InterferenceOnS1().PCurveOnSurf()->Value(SDdeb->InterferenceOnS1().FirstParameter());
      UV2 =
        SDdeb->InterferenceOnS2().PCurveOnSurf()->Value(SDdeb->InterferenceOnS2().FirstParameter());
      // The intersection of the fillet by a plane is attempted

      occ::handle<GeomAdaptor_Surface> HConge = ChFi3d_BoundSurf(DStr, SDdeb, 1, 2);
      ChFi3d_CoupeParPlan(cpdeb1,
                          cpdeb2,
                          HConge,
                          UV1,
                          UV2,
                          tol3d,
                          tol2d,
                          C3d,
                          Stripe->ChangeFirstPCurve(),
                          tolreached,
                          Pardeb,
                          Parfin,
                          plane);
      if (!plane)
      {
        ChFi3d_ComputeArete(cpdeb1,
                            SDdeb->InterferenceOnS1().PCurveOnSurf()->Value(
                              SDdeb->InterferenceOnS1().FirstParameter()),
                            cpdeb2,
                            SDdeb->InterferenceOnS2().PCurveOnSurf()->Value(
                              SDdeb->InterferenceOnS2().FirstParameter()),
                            DStr.Surface(SDdeb->Surf()).Surface(),
                            C3d,
                            Stripe->ChangeFirstPCurve(),
                            Pardeb,
                            Parfin,
                            tol3d,
                            tol2d,
                            tolreached,
                            0);
      }
      TopOpeBRepDS_Curve Crv(C3d, tolreached);
      Stripe->ChangeFirstCurve(DStr.AddCurve(Crv));
      Stripe->ChangeFirstParameters(Pardeb, Parfin);
      Stripe->ChangeIndexFirstPointOnS1(ChFi3d_IndexPointInDS(SDdeb->VertexFirstOnS1(), DStr));
      Stripe->ChangeIndexFirstPointOnS2(ChFi3d_IndexPointInDS(SDdeb->VertexFirstOnS2(), DStr));
      if (cpdeb1.IsOnArc())
      {
        ChFi3d_EnlargeBox(cpdeb1.Arc(), EFMap(cpdeb1.Arc()), cpdeb1.ParameterOnArc(), b1);
      }
      if (cpdeb2.IsOnArc())
      {
        ChFi3d_EnlargeBox(cpdeb2.Arc(), EFMap(cpdeb2.Arc()), cpdeb2.ParameterOnArc(), b2);
      }
      ChFi3d_EnlargeBox(DStr, Stripe, SDdeb, b1, b2, true);
      if (!cpdeb1.IsVertex())
      {
        ChFi3d_SetPointTolerance(DStr, b1, Stripe->IndexFirstPointOnS1());
      }
      if (!cpdeb2.IsVertex())
      {
        ChFi3d_SetPointTolerance(DStr, b2, Stripe->IndexFirstPointOnS2());
      }
    }
    else
    { // Case of a singular extremity
      if (cpdeb1.IsVertex())
      {
        ChFi3d_SingularExtremity(Stripe, DStr, cpdeb1.Vertex(), tol3d, tol2d);
      }
#ifdef CHFI3D_DEB
      else
      {
        std::cout << "MakeExtremities : Singularity out of Vertex !!" << std::endl;
      }
#endif
    }
  }
  const occ::handle<ChFiDS_SurfData>& SDfin   = Stripe->SetOfSurfData()->Sequence().Last();
  const ChFiDS_CommonPoint&           cpfin1  = SDfin->VertexLastOnS1();
  const ChFiDS_CommonPoint&           cpfin2  = SDfin->VertexLastOnS2();
  bool                                freefin = sp->LastStatus() == ChFiDS_FreeBoundary;
  if (!freefin && cpfin1.IsOnArc() && cpfin2.IsOnArc())
  {
    freefin = (IsFree(cpfin1.Arc(), EFMap) && IsFree(cpfin2.Arc(), EFMap));
  }
  if (freefin)
  {
    sp->SetLastStatus(ChFiDS_FreeBoundary);
    Bnd_Box b1, b2;
    if (!cpfin1.Point().IsEqual(cpfin2.Point(), 0))
    {
      bool     plane;
      gp_Pnt2d UV1, UV2;
      UV1 =
        SDfin->InterferenceOnS1().PCurveOnSurf()->Value(SDfin->InterferenceOnS1().LastParameter());
      UV2 =
        SDfin->InterferenceOnS2().PCurveOnSurf()->Value(SDfin->InterferenceOnS2().LastParameter());
      // Intersection of the fillet by a plane is attempted

      occ::handle<GeomAdaptor_Surface> HConge = ChFi3d_BoundSurf(DStr, SDfin, 1, 2);
      ChFi3d_CoupeParPlan(cpfin1,
                          cpfin2,
                          HConge,
                          UV1,
                          UV2,
                          tol3d,
                          tol2d,
                          C3d,
                          Stripe->ChangeLastPCurve(),
                          tolreached,
                          Pardeb,
                          Parfin,
                          plane);
      if (!plane)
      {
        ChFi3d_ComputeArete(cpfin1,
                            SDfin->InterferenceOnS1().PCurveOnSurf()->Value(
                              SDfin->InterferenceOnS1().LastParameter()),
                            cpfin2,
                            SDfin->InterferenceOnS2().PCurveOnSurf()->Value(
                              SDfin->InterferenceOnS2().LastParameter()),
                            DStr.Surface(SDfin->Surf()).Surface(),
                            C3d,
                            Stripe->ChangeLastPCurve(),
                            Pardeb,
                            Parfin,
                            tol3d,
                            tol2d,
                            tolreached,
                            0);
      }
      TopOpeBRepDS_Curve Crv(C3d, tolreached);
      Stripe->ChangeLastCurve(DStr.AddCurve(Crv));
      Stripe->ChangeLastParameters(Pardeb, Parfin);
      Stripe->ChangeIndexLastPointOnS1(ChFi3d_IndexPointInDS(SDfin->VertexLastOnS1(), DStr));
      Stripe->ChangeIndexLastPointOnS2(ChFi3d_IndexPointInDS(SDfin->VertexLastOnS2(), DStr));
      if (cpfin1.IsOnArc())
      {
        ChFi3d_EnlargeBox(cpfin1.Arc(), EFMap(cpfin1.Arc()), cpfin1.ParameterOnArc(), b1);
      }
      if (cpfin2.IsOnArc())
      {
        ChFi3d_EnlargeBox(cpfin2.Arc(), EFMap(cpfin2.Arc()), cpfin2.ParameterOnArc(), b2);
      }
      ChFi3d_EnlargeBox(DStr, Stripe, SDfin, b1, b2, false);
      if (!cpfin1.IsVertex())
      {
        ChFi3d_SetPointTolerance(DStr, b1, Stripe->IndexLastPointOnS1());
      }
      if (!cpfin2.IsVertex())
      {
        ChFi3d_SetPointTolerance(DStr, b2, Stripe->IndexLastPointOnS2());
      }
    }
    else
    { // Case of the single extremity
      if (cpfin1.IsVertex())
      {
        ChFi3d_SingularExtremity(Stripe, DStr, cpfin1.Vertex(), tol3d, tol2d);
      }
#ifdef CHFI3D_DEB
      else
      {
        std::cout << "MakeExtremities : Singularity out of Vertex !!" << std::endl;
      }
#endif
    }
  }
}

//=================================================================================================

static void ChFi3d_Purge(occ::handle<ChFiDS_Stripe>&   Stripe,
                         occ::handle<ChFiDS_SurfData>& SD,
                         const ChFiDS_CommonPoint&     VRef,
                         const bool                    isfirst,
                         const int                     ons,
                         int&                          intf,
                         int&                          intl)
{
  if (isfirst)
  {
    intf = 1;
  }
  else
  {
    intl = 1; // End.
  }
  int opp = 3 - ons;
  if (!SD->Vertex(isfirst, opp).IsOnArc() || SD->TwistOnS1() || SD->TwistOnS2())
  {
    NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& Seq =
      Stripe->ChangeSetOfSurfData()->ChangeSequence();
    if (isfirst)
    {
      Seq.Remove(1);
    }
    else
    {
      Seq.Remove(Seq.Length());
    }
    return;
  }
  if (ons == 1)
  {
    SD->ChangeIndexOfS1(0);
  }
  else
  {
    SD->ChangeIndexOfS2(0);
  }

  SD->ChangeVertex(!isfirst, ons) = VRef;
  SD->ChangeVertex(isfirst, ons)  = VRef;

  ChFiDS_FaceInterference& fi = SD->ChangeInterference(ons);
  if (isfirst)
  {
    fi.SetFirstParameter(fi.LastParameter());
  }
  else
  {
    fi.SetLastParameter(fi.FirstParameter());
  }
  fi.SetLineIndex(0);
}

//=======================================================================
// function : InsertAfter
// purpose  : insert Item after ref in Seq. If ref is null, the item is
//           inserted at the beginning.
//=======================================================================

static void InsertAfter(occ::handle<ChFiDS_Stripe>&   Stripe,
                        occ::handle<ChFiDS_SurfData>& Ref,
                        occ::handle<ChFiDS_SurfData>& Item)
{
  if (Ref == Item)
  {
    throw Standard_Failure("InsertAfter : twice the same surfdata.");
  }

  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& Seq =
    Stripe->ChangeSetOfSurfData()->ChangeSequence();

  if (Seq.IsEmpty() || Ref.IsNull())
  {
    Seq.Prepend(Item);
  }
  for (int i = 1; i <= Seq.Length(); i++)
  {
    if (Seq.Value(i) == Ref)
    {
      Seq.InsertAfter(i, Item);
      break;
    }
  }
}

//=================================================================================================

static void RemoveSD(occ::handle<ChFiDS_Stripe>&   Stripe,
                     occ::handle<ChFiDS_SurfData>& Prev,
                     occ::handle<ChFiDS_SurfData>& Next)
{
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& Seq =
    Stripe->ChangeSetOfSurfData()->ChangeSequence();
  if (Seq.IsEmpty())
  {
    return;
  }
  int iprev = 0, inext = 0;
  for (int i = 1; i <= Seq.Length(); i++)
  {
    if (Seq.Value(i) == Prev)
    {
      iprev = i + 1;
    }
    if (Seq.Value(i) == Next)
    {
      inext = i - 1;
      break;
    }
  }
  if (Prev.IsNull())
  {
    iprev = 1;
  }
  if (Next.IsNull())
  {
    inext = Seq.Length();
  }
  if (iprev <= inext)
  {
    Seq.Remove(iprev, inext);
  }
}

//=======================================================================
// function : InsertBefore
// purpose  : Insert item before ref in Seq. If ref is null, the item is
//           inserted in the queue.
//=======================================================================

static void InsertBefore(occ::handle<ChFiDS_Stripe>&   Stripe,
                         occ::handle<ChFiDS_SurfData>& Ref,
                         occ::handle<ChFiDS_SurfData>& Item)
{
  if (Ref == Item)
  {
    throw Standard_Failure("InsertBefore : twice the same surfdata.");
  }

  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& Seq =
    Stripe->ChangeSetOfSurfData()->ChangeSequence();

  if (Seq.IsEmpty() || Ref.IsNull())
  {
    Seq.Append(Item);
  }
  for (int i = 1; i <= Seq.Length(); i++)
  {
    if (Seq.Value(i) == Ref)
    {
      Seq.InsertBefore(i, Item);
      break;
    }
  }
}

//! The end theIsFirst of theSD held at the walk parameter theW where its side theOnS ran into an
//! obstacle: the walk may have gone on past it with that side unclassified (the extensions of
//! ComputeData, to -0.099 past a run-into at 0.169 on the plate R3 between feet R1), and the walk
//! on past the obstacle starts from that point; the other side, off every arc there, is the plain
//! point of the blend at theW.
static void ChFi3d_TrimEndAt(const occ::handle<ChFiDS_SurfData>& theSD,
                             const bool                          theIsFirst,
                             const int                           theOnS,
                             const double                        theW,
                             const TopOpeBRepDS_DataStructure&   theDS)
{
  const occ::handle<Geom_Surface> aBlend = theDS.Surface(theSD->Surf()).Surface();
  for (int aS = 1; aS <= 2; ++aS)
  {
    ChFiDS_FaceInterference& aFI = theSD->ChangeInterference(aS);
    if (aS != theOnS && theSD->Vertex(theIsFirst, aS).IsOnArc())
    {
      continue;
    }
    if (theIsFirst)
    {
      aFI.SetFirstParameter(theW);
    }
    else
    {
      aFI.SetLastParameter(theW);
    }
    if (aS != theOnS)
    {
      const gp_Pnt2d     anUV = aFI.PCurveOnSurf()->Value(theW);
      ChFiDS_CommonPoint aPlain;
      aPlain.Reset();
      aPlain.SetPoint(aBlend->Value(anUV.X(), anUV.Y()));
      aPlain.SetParameter(theW);
      aPlain.SetTolerance(theSD->Vertex(theIsFirst, theOnS).Tolerance());
      theSD->ChangeVertex(theIsFirst, aS) = aPlain;
    }
  }
  // the spine parameters of the end follow, as the cut at the meet of two faces beyond sets them
  if (theIsFirst)
  {
    theSD->FirstSpineParam(theW);
  }
  else
  {
    theSD->LastSpineParam(theW);
  }
}

//=================================================================================================

void ChFi3d_Builder::PerformSetOfSurfOnElSpine(const occ::handle<ChFiDS_ElSpine>&     HGuide,
                                               occ::handle<ChFiDS_Stripe>&            Stripe,
                                               occ::handle<BRepTopAdaptor_TopolTool>& It1,
                                               occ::handle<BRepTopAdaptor_TopolTool>& It2,
                                               const bool                             Simul)
{
  ChFiDS_ElSpine& Guide = *HGuide;

  occ::handle<ChFiDS_ElSpine> OffsetHGuide;
  occ::handle<ChFiDS_Spine>&  Spine = Stripe->ChangeSpine();
  if (Spine->Mode() == ChFiDS_ConstThroatWithPenetrationChamfer)
  {
    NCollection_List<occ::handle<ChFiDS_ElSpine>>& ll        = Spine->ChangeElSpines();
    NCollection_List<occ::handle<ChFiDS_ElSpine>>& ll_offset = Spine->ChangeOffsetElSpines();
    NCollection_List<occ::handle<ChFiDS_ElSpine>>::Iterator ILES(ll), ILES_offset(ll_offset);
    for (; ILES.More(); ILES.Next(), ILES_offset.Next())
    {
      const occ::handle<ChFiDS_ElSpine>& aHElSpine = ILES.Value();
      if (aHElSpine == HGuide)
      {
        OffsetHGuide = ILES_offset.Value();
      }
    }
  }

  double wf        = Guide.FirstParameter();
  double wl        = Guide.LastParameter();
  double locfleche = (wl - wf) * fleche;
  double wfsav = wf, wlsav = wl;
  if (!Guide.IsPeriodic())
  {
    // Now the ElSpine is artificially extended to help rsnld.
    double prab = 0.01;
    Guide.FirstParameter(wf - prab * (wl - wf));
    Guide.LastParameter(wl + prab * (wl - wf));
    if (!OffsetHGuide.IsNull())
    {
      OffsetHGuide->FirstParameter(wf - prab * (wl - wf));
      OffsetHGuide->LastParameter(wl + prab * (wl - wf));
    }
  }
  // occ::handle<ChFiDS_Spine>&  Spine = Stripe->ChangeSpine();
  int    ii, nbed = Spine->NbEdges();
  double lastedlastp = Spine->LastParameter(nbed);

  TopOpeBRepDS_DataStructure& DStr = myDS->ChangeDS();

  occ::handle<ChFiDS_SurfData> ref = Guide.Previous();
  occ::handle<ChFiDS_SurfData> refbis, SD;
  occ::handle<ChFiDS_SurfData> raf = Guide.Next();
  RemoveSD(Stripe, ref, raf);

  occ::handle<BRepAdaptor_Surface> HS1 = new BRepAdaptor_Surface();
  occ::handle<BRepAdaptor_Surface> HS2 = new BRepAdaptor_Surface();
  occ::handle<BRepAdaptor_Surface> HS3, HS4;
  occ::handle<BRepAdaptor_Surface> HSref1 = new BRepAdaptor_Surface();
  occ::handle<BRepAdaptor_Surface> HSref2 = new BRepAdaptor_Surface();
  occ::handle<BRepAdaptor_Curve2d> HC1, HC2;
  occ::handle<BRepAdaptor_Curve2d> HCref1   = new BRepAdaptor_Curve2d();
  occ::handle<BRepAdaptor_Curve2d> HCref2   = new BRepAdaptor_Curve2d();
  bool                             decroch1 = false, decroch2 = false;
  // a piece rolled on the top edge of the slanted side of the end it walks to: it ends at the fold,
  // where the ball touches the side
  bool        aRolledOnTheEdge = false;
  bool        RecP1 = false, RecS1 = false, RecRst1 = false, obstacleon1 = false;
  bool        RecP2 = false, RecS2 = false, RecRst2 = false, obstacleon2 = false;
  gp_Pnt2d    pp1, pp2, pp3, pp4;
  double      w1 = 0., w2 = 0.;
  math_Vector Soldep(1, 4);
  math_Vector SoldepCS(1, 3);
  math_Vector SoldepCC(1, 2);

  // Restore a neighboring KPart.
  // If no neighbor calculation start point.
  bool   forward = true;
  bool   Inside  = false;
  double First   = wf;
  double Last    = wl;
  bool   Ok1 = true, Ok2 = true;
  // Restore the next KPart if it exists
  TopoDS_Vertex Vref;
  if (ref.IsNull() && raf.IsNull())
  {
    // sinon solution approchee.
    Inside = true;

    StartSol(Stripe, HGuide, HS1, HS2, It1, It2, pp1, pp2, First);

    Last = wf;
    if (Guide.IsPeriodic())
    {
      Last = First - Guide.Period();
      Guide.SaveFirstParameter();
      Guide.FirstParameter(Last);
      Guide.SaveLastParameter();
      Guide.LastParameter(First * 1.1); // Extension to help rsnld.
      if (!OffsetHGuide.IsNull())
      {
        OffsetHGuide->SaveFirstParameter();
        OffsetHGuide->FirstParameter(Last);
        OffsetHGuide->SaveLastParameter();
        OffsetHGuide->LastParameter(First * 1.1); // Extension to help rsnld.
      }
    }
  }
  else
  {
    if (!Spine->IsPeriodic() && (wl - lastedlastp > -tolesp))
    {
      Vref = Spine->LastVertex();
    }
    if (ref.IsNull())
    {
      if (!Spine->IsPeriodic() && (wf < tolesp))
      {
        Vref = Spine->FirstVertex();
      }
      ref     = raf;
      forward = false;
      First   = wl;
      Last    = Guide.FirstParameter();
    }

    Ok1 = StartSol(Spine,
                   HS1,
                   pp1,
                   HC1,
                   w1,
                   ref,
                   !forward,
                   1,
                   HSref1,
                   HCref1,
                   RecP1,
                   RecS1,
                   RecRst1,
                   obstacleon1,
                   HS3,
                   pp3,
                   decroch1,
                   Vref);
    Ok2 = StartSol(Spine,
                   HS2,
                   pp2,
                   HC2,
                   w2,
                   ref,
                   !forward,
                   2,
                   HSref2,
                   HCref2,
                   RecP2,
                   RecS2,
                   RecRst2,
                   obstacleon2,
                   HS4,
                   pp4,
                   decroch2,
                   Vref);
    HC1.Nullify();
    HC2.Nullify();

    if (Ok1 == 1 && Ok2 == 1)
    {
      if (forward)
      {
        Guide.FirstParameter(wf);
        if (!OffsetHGuide.IsNull())
        {
          OffsetHGuide->FirstParameter(wf);
        }
      }
      else
      {
        Guide.LastParameter(wl);
        if (!OffsetHGuide.IsNull())
        {
          OffsetHGuide->LastParameter(wl);
        }
      }
    }
  }
  bool fini     = false;
  bool complete = Inside;
  if (!Guide.IsPeriodic())
  {
    int indf = Spine->Index(wf);
    int indl = Spine->Index(wl, false);
    if (Spine->IsPeriodic() && (indl < indf))
    {
      indl += nbed;
    }
    nbed = indl - indf + 1;
  }
  // No Max at the touch : 20 points by edge at average without
  // counting the extensions.

  double bidf = wf, bidl = wl;
  if (!Spine->IsPeriodic())
  {
    bidf = std::max(0., wf);
    bidl = std::min(wl, Spine->LastParameter(Spine->NbEdges()));
    // PMN 20/07/98 : Attention in case if there is only extension
    if ((bidl - bidf) < 0.01 * Spine->LastParameter(Spine->NbEdges()))
    {
      bidf = wf;
      bidl = wl;
    }
  }
  double MaxStep  = (bidl - bidf) * 0.05 / nbed;
  double Firstsov = 0.;
  int    intf = 0, intl = 0;
  // the walks on past an obstacle at the first and at the last end (ChFi3d_KeepSurface)
  int aWalkedOnF = 0, aWalkedOnL = 0;
  while (!fini)
  {
    aRolledOnTheEdge = false;
    // are these the ends (no extension on periodic).
    Ok1 = true, Ok2 = true;
    if (!Spine->IsPeriodic())
    {
      if (wf < tolesp && (complete == Inside))
      {
        if (Spine->FirstStatus() == ChFiDS_OnSame)
        {
          intf = 2;
        }
        else
        {
          intf = 1;
        }
      }
      if (Spine->IsTangencyExtremity(true))
      {
        intf = 4;
        Guide.FirstParameter(wfsav);
        if (!OffsetHGuide.IsNull())
        {
          OffsetHGuide->FirstParameter(wfsav);
        }
      }
      if (wl - lastedlastp > -tolesp)
      {
        if (Spine->LastStatus() == ChFiDS_OnSame)
        {
          intl = 2;
        }
        else
        {
          intl = 1;
        }
      }
      if (Spine->IsTangencyExtremity(false))
      {
        intl = 4;
        Guide.LastParameter(wlsav);
        if (!OffsetHGuide.IsNull())
        {
          OffsetHGuide->LastParameter(wlsav);
        }
      }
    }
    if (intf && !forward)
    {
      Vref = Spine->FirstVertex();
    }
    if (intl && forward)
    {
      Vref = Spine->LastVertex();
    }
    if (!ref.IsNull())
    {
      Ok1 = StartSol(Spine,
                     HS1,
                     pp1,
                     HC1,
                     w1,
                     ref,
                     !forward,
                     1,
                     HSref1,
                     HCref1,
                     RecP1,
                     RecS1,
                     RecRst1,
                     obstacleon1,
                     HS3,
                     pp3,
                     decroch1,
                     Vref);
      Ok2 = StartSol(Spine,
                     HS2,
                     pp2,
                     HC2,
                     w2,
                     ref,
                     !forward,
                     2,
                     HSref2,
                     HCref2,
                     RecP2,
                     RecS2,
                     RecRst2,
                     obstacleon2,
                     HS4,
                     pp4,
                     decroch2,
                     Vref);
    }

    // No more connected faces. Construction of the tangent plane to continue the path
    // till the output on the other face.
    if ((!Ok1 && HC1.IsNull()) || (!Ok2 && HC2.IsNull()))
    {
      if ((intf && !forward) || (intl && forward))
      {
        if (!Ok1)
        {
          ChFi3d_BuildPlane(DStr, HS1, pp1, ref, !forward, 1);
        }
        if (!Ok2)
        {
          ChFi3d_BuildPlane(DStr, HS2, pp2, ref, !forward, 2);
        }
        if (intf)
        {
          intf = 5;
        }
        else if (intl)
        {
          intl = 5;
        }
        if (forward)
        {
          Guide.FirstParameter(wf);
          if (!OffsetHGuide.IsNull())
          {
            OffsetHGuide->FirstParameter(wf);
          }
        }
        else
        {
          Guide.LastParameter(wl);
          if (!OffsetHGuide.IsNull())
          {
            OffsetHGuide->LastParameter(wl);
          }
        }
      }
      else
      {
        throw Standard_Failure("PerformSetOfSurfOnElSpine : Chaining is impossible.");
      }
    }

    // Definition of the domain of patch It1, It2
    const occ::handle<Adaptor3d_Surface>& HSon1 = HS1; // to avoid ambiguity
    const occ::handle<Adaptor3d_Surface>& HSon2 = HS2; // to avoid ambiguity
    It1->Initialize(HSon1);
    It2->Initialize(HSon2);

    // Calculate one (several if singularity) SurfaData
    SD = new ChFiDS_SurfData();
    NCollection_Sequence<occ::handle<ChFiDS_SurfData>> SeqSD;
    SeqSD.Append(SD);

    if (obstacleon1 && obstacleon2)
    {
      TopAbs_Orientation Or1   = HSref1->Face().Orientation();
      TopAbs_Orientation Or2   = HSref2->Face().Orientation();
      int                Choix = ChFi3d::NextSide(Or1,
                                   Or2,
                                   Stripe->OrientationOnFace1(),
                                   Stripe->OrientationOnFace2(),
                                   Stripe->Choix());

      // Calculate the criterion of Choice edge / edge
      if (Choix % 2 == 0)
      {
        Choix = 4;
      }
      else
      {
        Choix = 1;
      }

      SoldepCC(1) = w1;
      SoldepCC(2) = w2;
      if (Simul)
      {
        SimulSurf(SD,
                  HGuide,
                  Spine,
                  Choix,
                  HS1,
                  It1,
                  HC1,
                  HSref1,
                  HCref1,
                  decroch1,
                  Or1,
                  HS2,
                  It2,
                  HC2,
                  HSref2,
                  HCref2,
                  decroch2,
                  Or2,
                  locfleche,
                  tolesp,
                  First,
                  Last,
                  Inside,
                  Inside,
                  forward,
                  RecP1,
                  RecRst1,
                  RecP2,
                  RecRst2,
                  SoldepCC);
      }
      else
      {
        PerformSurf(SeqSD,
                    HGuide,
                    Spine,
                    Choix,
                    HS1,
                    It1,
                    HC1,
                    HSref1,
                    HCref1,
                    decroch1,
                    Or1,
                    HS2,
                    It2,
                    HC2,
                    HSref2,
                    HCref2,
                    decroch2,
                    Or2,
                    MaxStep,
                    locfleche,
                    tolesp,
                    First,
                    Last,
                    Inside,
                    Inside,
                    forward,
                    RecP1,
                    RecRst1,
                    RecP2,
                    RecRst2,
                    SoldepCC);
      }
      SD->ChangeIndexOfS1(DStr.AddShape(HS1->Face()));
      SD->ChangeIndexOfS2(DStr.AddShape(HS2->Face()));
    }
    else if (obstacleon1)
    {
      TopAbs_Orientation Or1   = HSref1->Face().Orientation();
      TopAbs_Orientation Or2   = HS2->Face().Orientation();
      int                Choix = ChFi3d::NextSide(Or1,
                                   Or2,
                                   Stripe->OrientationOnFace1(),
                                   Stripe->OrientationOnFace2(),
                                   -Stripe->Choix());
      if (Choix % 2 == 1)
      {
        Choix++;
      }
      else
      {
        Choix--;
      }
      SoldepCS(3) = w1;
      SoldepCS(1) = pp2.X();
      SoldepCS(2) = pp2.Y();
      if (Simul)
      {
        SimulSurf(SD,
                  HGuide,
                  Spine,
                  Choix,
                  HS1,
                  It1,
                  HC1,
                  HSref1,
                  HCref1,
                  decroch1,
                  HS2,
                  It2,
                  Or2,
                  locfleche,
                  tolesp,
                  First,
                  Last,
                  Inside,
                  Inside,
                  forward,
                  RecP1,
                  RecS2,
                  RecRst1,
                  SoldepCS);
      }
      else
      {
        PerformSurf(SeqSD,
                    HGuide,
                    Spine,
                    Choix,
                    HS1,
                    It1,
                    HC1,
                    HSref1,
                    HCref1,
                    decroch1,
                    HS2,
                    It2,
                    Or2,
                    MaxStep,
                    locfleche,
                    tolesp,
                    First,
                    Last,
                    Inside,
                    Inside,
                    forward,
                    RecP1,
                    RecS2,
                    RecRst1,
                    SoldepCS);
      }
      SD->ChangeIndexOfS1(DStr.AddShape(HS1->Face()));
      SD->ChangeIndexOfS2(DStr.AddShape(HS2->Face()));
      // a piece that stops where its other side crosses the seam of its face is not at its fold:
      // the walk goes on (the foot of a boss whose wall is one cylinder with the round corner)
      aRolledOnTheEdge = ChFi3d_EdgeOfFace(HC1->Edge(), RunOutSide(Spine, !forward))
                         && !ChFi3d_StopsOnASeam(DStr, SD, !forward, 2);
      decroch2 = false;
    }
    else if (obstacleon2)
    {
      TopAbs_Orientation Or1   = HS1->Face().Orientation();
      TopAbs_Orientation Or2   = HSref2->Face().Orientation();
      int                Choix = ChFi3d::NextSide(Or1,
                                   Or2,
                                   Stripe->OrientationOnFace1(),
                                   Stripe->OrientationOnFace2(),
                                   Stripe->Choix());
      SoldepCS(3)              = w2;
      SoldepCS(1)              = pp1.X();
      SoldepCS(2)              = pp1.Y();
      if (Simul)
      {
        SimulSurf(SD,
                  HGuide,
                  Spine,
                  Choix,
                  HS1,
                  It1,
                  Or1,
                  HS2,
                  It2,
                  HC2,
                  HSref2,
                  HCref2,
                  decroch2,
                  locfleche,
                  tolesp,
                  First,
                  Last,
                  Inside,
                  Inside,
                  forward,
                  RecP2,
                  RecS1,
                  RecRst2,
                  SoldepCS);
      }
      else
      {
        PerformSurf(SeqSD,
                    HGuide,
                    Spine,
                    Choix,
                    HS1,
                    It1,
                    Or1,
                    HS2,
                    It2,
                    HC2,
                    HSref2,
                    HCref2,
                    decroch2,
                    MaxStep,
                    locfleche,
                    tolesp,
                    First,
                    Last,
                    Inside,
                    Inside,
                    forward,
                    RecP2,
                    RecS1,
                    RecRst2,
                    SoldepCS);
      }
      SD->ChangeIndexOfS1(DStr.AddShape(HS1->Face()));
      SD->ChangeIndexOfS2(DStr.AddShape(HS2->Face()));
      // a piece that stops where its other side crosses the seam of its face is not at its fold:
      // the walk goes on (the foot of a boss whose wall is one cylinder with the round corner)
      aRolledOnTheEdge = ChFi3d_EdgeOfFace(HC2->Edge(), RunOutSide(Spine, !forward))
                         && !ChFi3d_StopsOnASeam(DStr, SD, !forward, 1);
      decroch1 = false;
    }
    else
    {
      const occ::handle<Adaptor3d_TopolTool>& aTT1 = It1; // to avoid ambiguity
      const occ::handle<Adaptor3d_TopolTool>& aTT2 = It2; // to avoid ambiguity
      CallPerformSurf(Stripe,
                      Simul,
                      SeqSD,
                      SD,
                      HGuide,
                      Spine,
                      HS1,
                      HS3,
                      pp1,
                      pp3,
                      aTT1,
                      HS2,
                      HS4,
                      pp2,
                      pp4,
                      aTT2,
                      MaxStep,
                      locfleche,
                      tolesp,
                      First,
                      Last,
                      Inside,
                      Inside,
                      forward,
                      RecS1,
                      RecS2,
                      Soldep,
                      intf,
                      intl,
                      HS1,
                      HS2);
      decroch1 = decroch2 = false;
    }

    if (!done)
    { // Case of fail
      if ((!Ok1 && !obstacleon1) || (!Ok2 && !obstacleon2))
      {
        // Fail in a part of extension is not serious
        // Here one stops.
        done   = true;
        Inside = false;
        if (forward)
        {
          intl = 1;
        }
        else
        {
          intf = 1;
        }
      }
      else
      { // Otherwise invalidation of the stripe.
        Spine->SetErrorStatus(ChFiDS_WalkingFailure);
        throw Standard_Failure("CallPerformSurf : Path failed!");
      }
    }

    else
    {
      refbis = ref;
      if (forward)
      {
        for (ii = 1; ii <= SeqSD.Length(); ii++)
        {
          SD = SeqSD(ii);
          SD->ChangeIndexOfS1(DStr.AddShape(HS1->Face()));
          if (obstacleon1)
          {
            SD->SetIndexOfC1(DStr.AddShape(HC1->Edge()));
          }
          SD->ChangeIndexOfS2(DStr.AddShape(HS2->Face()));
          if (obstacleon2)
          {
            SD->SetIndexOfC2(DStr.AddShape(HC2->Edge()));
          }
          InsertAfter(Stripe, refbis, SD);
          refbis = SD;
        }
      }
      else
      {
        for (ii = SeqSD.Length(); ii >= 1; ii--)
        {
          SD = SeqSD(ii);
          SD->ChangeIndexOfS1(DStr.AddShape(HS1->Face()));
          if (obstacleon1)
          {
            SD->SetIndexOfC1(DStr.AddShape(HC1->Edge()));
          }
          SD->ChangeIndexOfS2(DStr.AddShape(HS2->Face()));
          if (obstacleon2)
          {
            SD->SetIndexOfC2(DStr.AddShape(HC2->Edge()));
          }
          InsertBefore(Stripe, refbis, SD);
          refbis = SD;
        }
      }

      if (!Ok1 && !obstacleon1)
      {
        // clean infos on the plane of extension.
        ChFi3d_Purge(Stripe, SD, ref->Vertex(!forward, 1), !forward, 1, intf, intl);
      }

      if (!Ok2 && !obstacleon2)
      {
        // clean infos on the plane of extension.
        ChFi3d_Purge(Stripe, SD, ref->Vertex(!forward, 2), !forward, 2, intf, intl);
      }

      // The end. The reference is changed.
      ref = refbis;
    }

    if (Inside)
    { // There are starting solutions for the next.
      Inside   = false;
      Firstsov = First;
      if (Guide.IsPeriodic())
      {
        complete = false;
        wf       = Guide.FirstParameter();
        wl       = Guide.LastParameter();
      }
    }
    if (forward)
    {
      fini =
        ((wl - Last) <= 10. * tolesp || (intl && !(obstacleon1 || obstacleon2))); // General case
      // the walk on past an obstacle is the last piece at its end; a walk stopped short of the
      // spine end on its last edge (intl is set as soon as the walk is on that edge: from the first
      // piece of a spine of one edge) where a side of the piece last laid stands on an arc into an
      // obstacle it is kept on its surface past walks on once, so a second obstacle on that edge is
      // not walked
      if (aWalkedOnL > 0 || RanOutAlongTheEdge(Stripe, false)
          || (aRolledOnTheEdge && myRunOutCuts.Contains(Spine->LastVertex())))
      {
        fini = true;
      }
      else if (fini && intl && (wl - Last) > 10. * tolesp
               && OverflowOf(Spine) == ChFi3d_KeepSurface)
      {
        const occ::handle<ChFiDS_SurfData>& anEnd = Stripe->SetOfSurfData()->Sequence().Last();
        for (int aS = 1; aS <= 2 && fini; ++aS)
        {
          if (ChFi3d_RunsIntoObstacle(myEFMap,
                                      anEnd->Vertex(false, aS),
                                      TopoDS::Face(DStr.Shape(anEnd->Index(aS))),
                                      Spine->LastVertex(),
                                      myOverflowed))
          {
            fini = false;
            ++aWalkedOnL;
            ref  = anEnd;
            Last = anEnd->Vertex(false, aS).Parameter();
            ChFi3d_TrimEndAt(anEnd, false, aS, Last, DStr);
          }
        }
      }

      if (!fini && Guide.IsPeriodic() && ((wl - Last) < Guide.Period() * 1.e-3))
      {
        // It is tested if reframing of extremes is done at the same edge
        // Loop Condition
        occ::handle<ChFiDS_SurfData> thefirst, thelast;
        thefirst = Stripe->SetOfSurfData()->Sequence().First();
        thelast  = Stripe->SetOfSurfData()->Sequence().Last();

        if (thefirst->VertexFirstOnS1().IsOnArc() && thelast->VertexLastOnS1().IsOnArc())
        {
          fini = thefirst->VertexFirstOnS1().Arc().IsSame(thelast->VertexLastOnS1().Arc());
        }
        if (!fini && thefirst->VertexFirstOnS2().IsOnArc() && thelast->VertexLastOnS2().IsOnArc())
        {
          fini = thefirst->VertexFirstOnS2().Arc().IsSame(thelast->VertexLastOnS2().Arc());
        }

        if (fini)
        {
          return; // It is ended!
        }
      }

      if (fini && complete)
      {
        // restart in the opposite direction.
        ref     = Stripe->SetOfSurfData()->Sequence().First();
        forward = false;
        fini    = false;
        First   = Firstsov;
      }
      else
      {
        First = Last;
        Last  = wl;
      }
    }
    if (!forward)
    {
      fini     = ((First - wf) <= 10. * tolesp || (intf && !(obstacleon1 || obstacleon2)));
      // the same at the first end
      if (aWalkedOnF > 0 || RanOutAlongTheEdge(Stripe, true)
          || (aRolledOnTheEdge && myRunOutCuts.Contains(Spine->FirstVertex())))
      {
        fini = true;
      }
      else if (fini && intf && (First - wf) > 10. * tolesp
               && OverflowOf(Spine) == ChFi3d_KeepSurface)
      {
        const occ::handle<ChFiDS_SurfData>& anEnd = Stripe->SetOfSurfData()->Sequence().First();
        for (int aS = 1; aS <= 2 && fini; ++aS)
        {
          if (ChFi3d_RunsIntoObstacle(myEFMap,
                                      anEnd->Vertex(true, aS),
                                      TopoDS::Face(DStr.Shape(anEnd->Index(aS))),
                                      Spine->FirstVertex(),
                                      myOverflowed))
          {
            fini = false;
            ++aWalkedOnF;
            ref   = anEnd;
            First = anEnd->Vertex(true, aS).Parameter();
            ChFi3d_TrimEndAt(anEnd, true, aS, First, DStr);
          }
        }
      }
      complete = false;
      Last     = wf;
    }
  }
  // The initial state is restored
  if (!Guide.IsPeriodic())
  {
    Guide.FirstParameter(wfsav);
    Guide.LastParameter(wlsav);
    if (!OffsetHGuide.IsNull())
    {
      OffsetHGuide->FirstParameter(wfsav);
      OffsetHGuide->LastParameter(wlsav);
    }
  }
}

//=================================================================================================

//! THE CYLINDER OF A ROUNDING KEPT ON ITS EDGE WIDER THAN ITS FACE laid to roll on the far edge of
//! that face (or of both): a side whose contact line lies off its face along the whole spine rolls
//! on the straight edge of that face between the spine and the contact, the other side touching its
//! plane where it still can, else the arc runs through both far edges. False, theSD untouched,
//! where the faces are not planes, the spine edge is not straight, its faces lean neither convex
//! nor concave, a contact lies off its face along part of the spine only, both lie on their faces,
//! the new contact leaves the other face, or the arc passes the plane of either face or of a face
//! beyond a far edge.
static bool ChFi3d_RollOnFarEdge(TopOpeBRepDS_DataStructure&         theDS,
                                 const ChFiDS_Map&                   theEFMap,
                                 const occ::handle<ChFiDS_SurfData>& theSD,
                                 const TopoDS_Face&                  theF1,
                                 const TopoDS_Face&                  theF2,
                                 const TopoDS_Edge&                  theSpineEdge,
                                 ChFi3d_FaceTools&                   theTools);

//! The faces beyond that cut the sides of a rounding kept on its surface: Beyond[s] for side s,
//! null for a side laid on its own face.
struct ChFi3d_CutSides
{
  TopoDS_Face Beyond[3];
};

//! KEPT ON ITS SURFACE, A ROUNDING WIDER THAN ITS FACE ALONG THE WHOLE SPINE is cut by the plane
//! face beyond the far edge of that face: the cylinder stays tangent to both planes, its side T
//! laid on the face B beyond the straight far edge E of T along the line the cylinder crosses B at;
//! T is eaten whole. Wider than both faces, each side is so cut by the face beyond its own far edge
//! and both faces are eaten: a block of 10 rounded R12 at its top front edge keeps 693.204929892,
//! the block inside the cylinder, cut by its bottom and its back. A concave edge fills from the air
//! likewise, the bounds of its faces turned, covering its face and no face past the one beyond: the
//! bottom of a slot 2 x 3 rounded
//! R2.5 past it is cut by the opposite wall. theCut tells the faces beyond; false, theSD untouched,
//! where the faces are not planes, the edge not straight or leaning both ways, no contact lies off
//! along the whole spine or one lies off in part, a face beyond is no plane along the spine, or a
//! crossing lies off it (a concave fill would have that face grow over the slot).
static bool ChFi3d_CutOnFaceBeyond(TopOpeBRepDS_DataStructure&         theDS,
                                   const ChFiDS_Map&                   theEFMap,
                                   const occ::handle<ChFiDS_SurfData>& theSD,
                                   const TopoDS_Face&                  theF1,
                                   const TopoDS_Face&                  theF2,
                                   const TopoDS_Edge&                  theSpineEdge,
                                   ChFi3d_FaceTools&                   theTools,
                                   ChFi3d_CutSides&                    theCut);

void ChFi3d_Builder::PerformSetOfKPart(occ::handle<ChFiDS_Stripe>& Stripe, const bool Simul)
{
  TopOpeBRepDS_DataStructure&      DStr  = myDS->ChangeDS();
  occ::handle<ChFiDS_Spine>&       Spine = Stripe->ChangeSpine();
  occ::handle<BRepAdaptor_Surface> HS1, HS2;
  TopAbs_Orientation               Or1, Or2, RefOr1, RefOr2;
  int                              RefChoix;

  // initialization of the stripe.
  Stripe->Reset();
  occ::handle<NCollection_HSequence<occ::handle<ChFiDS_SurfData>>>& HData =
    Stripe->ChangeSetOfSurfData();
  HData = new NCollection_HSequence<occ::handle<ChFiDS_SurfData>>();
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& SeqSurf = HData->ChangeSequence();

  StripeOrientations(Spine, RefOr1, RefOr2, RefChoix);
  Stripe->OrientationOnFace1(RefOr1);
  Stripe->OrientationOnFace2(RefOr2);
  Stripe->Choix(RefChoix);

  occ::handle<BRepTopAdaptor_TopolTool> It1 = new BRepTopAdaptor_TopolTool();
  occ::handle<BRepTopAdaptor_TopolTool> It2 = new BRepTopAdaptor_TopolTool();

  double WFirst, WLast = 0.;
  gp_Vec TFirst, TLast, TEndPeriodic;
  gp_Pnt PFirst, PLast, PEndPeriodic;
  bool   intf = false, intl = false;

  ChFiDS_ElSpine              anElSpine, anOffsetElSpine;
  occ::handle<ChFiDS_ElSpine> CurrentHE       = new ChFiDS_ElSpine(anElSpine);
  occ::handle<ChFiDS_ElSpine> CurrentOffsetHE = new ChFiDS_ElSpine(anOffsetElSpine);
  Spine->D1(Spine->FirstParameter(), PFirst, TFirst);
  CurrentHE->FirstParameter(Spine->FirstParameter());
  CurrentHE->SetFirstPointAndTgt(PFirst, TFirst);
  CurrentOffsetHE->FirstParameter(Spine->FirstParameter());
  CurrentOffsetHE->SetFirstPointAndTgt(PFirst, TFirst);

  bool YaKPart        = false;
  int  iedgelastkpart = 0;

  double WStartPeriodic = 0.;
  double WEndPeriodic   = Spine->LastParameter(Spine->NbEdges());
  Spine->D1(WEndPeriodic, PEndPeriodic, TEndPeriodic);

  // Construction of particular cases.

  for (int iedge = 1; iedge <= Spine->NbEdges(); iedge++)
  {

    ConexFaces(Spine, iedge, HS1, HS2);

    if (ChFi3d_KParticular(Spine, iedge, *HS1, *HS2))
    {
      // an end of the spine stopped at a vertex inside its faces is cut there, not run on to where
      // the faces end
      intf = ((iedge == 1) && !Spine->IsPeriodic() && !Spine->IsStoppedExtremity(true));
      intl = ((iedge == Spine->NbEdges()) && !Spine->IsPeriodic() && !Spine->IsStoppedExtremity(false));
      Or1  = HS1->Face().Orientation();
      Or2  = HS2->Face().Orientation();
      ChFi3d::NextSide(Or1, Or2, RefOr1, RefOr2, RefChoix);
      // the tools of the faces are made once a build: a stripe on a face of 1604 edges makes the
      // arcs of all of them at each of its edges otherwise
      It1 = myFaceTools.TopolTool(HS1);
      It2 = myFaceTools.TopolTool(HS2);

      occ::handle<ChFiDS_SurfData>                       SD = new ChFiDS_SurfData();
      NCollection_Sequence<occ::handle<ChFiDS_SurfData>> LSD;

      // the particular case laid; kept on its edge and wider than a face, it rolls on that face's
      // far edge
      const auto aLaid = [&]() {
        if (!ChFiKPart_ComputeData::Compute(DStr, SD, HS1, HS2, Or1, Or2, Spine, iedge))
        {
          return false;
        }
        if (OverflowOf(Spine) == ChFi3d_KeepEdge)
        {
          ChFi3d_RollOnFarEdge(DStr,
                               myEFMap,
                               SD,
                               HS1->Face(),
                               HS2->Face(),
                               Spine->Edges(iedge),
                               myFaceTools);
        }
        else
        {
          // kept on its surface and wider than a face along the whole spine, it is cut by the face
          // beyond that face's far edge, which the side cut is then hatched on - each side so where
          // it is wider than both
          ChFi3d_CutSides aCut;
          if (ChFi3d_CutOnFaceBeyond(DStr,
                                     myEFMap,
                                     SD,
                                     HS1->Face(),
                                     HS2->Face(),
                                     Spine->Edges(iedge),
                                     myFaceTools,
                                     aCut))
          {
            for (const int aSide : {1, 2})
            {
              if (aCut.Beyond[aSide].IsNull())
              {
                continue;
              }
              occ::handle<BRepAdaptor_Surface>&      aHS  = aSide == 1 ? HS1 : HS2;
              occ::handle<BRepTopAdaptor_TopolTool>& anIt = aSide == 1 ? It1 : It2;
              aHS                                         = new BRepAdaptor_Surface();
              myFaceTools.InitBounded(*aHS, aCut.Beyond[aSide]);
              // a tool of its own: the tool of the face kept for the build is not set on another
              const occ::handle<Adaptor3d_Surface>& aHSon = aHS;
              anIt                                        = new BRepTopAdaptor_TopolTool();
              anIt->Initialize(aHSon);
            }
          }
        }
        return true;
      };
      if (!aLaid())
      {
      }
      else if (!SplitKPart(SD, LSD, Spine, iedge, HS1, It1, HS2, It2, intf, intl))
      {
        LSD.Clear();
      }
      else
      {
        iedgelastkpart = iedge;
      }
      if (Spine->IsPeriodic())
      { // debug provisory for SD that arrive in disorder.
        int    nbsd   = LSD.Length();
        double period = Spine->Period();
        double wfp = WStartPeriodic, wlp = WEndPeriodic;
        //  modified by NIZHNY-EAP Thu Nov 25 12:57:53 1999 ___BEGIN___
        if (!YaKPart && nbsd > 0)
        {
          //	if(!YaKPart){
          //  modified by NIZHNY-EAP Thu Nov 25 12:57:57 1999 ___END___
          occ::handle<ChFiDS_SurfData> firstSD = LSD.ChangeValue(1);
          double                       wwf     = firstSD->FirstSpineParam();
          double                       wwl     = firstSD->LastSpineParam();
          wwf                                  = ChFi3d_InPeriod(wwf, wfp, wlp, tolesp);
          wwl                                  = ChFi3d_InPeriod(wwl, wfp, wlp, tolesp);
          if (wwl <= wwf + tolesp)
          {
            wwl += period;
          }
          wfp = wwf;
          wlp = wfp + period;
        }
        for (int j = 1; j < nbsd; j++)
        {
          occ::handle<ChFiDS_SurfData> jSD = LSD.Value(j);
          for (int k = j + 1; k <= nbsd; k++)
          {
            occ::handle<ChFiDS_SurfData> kSD = LSD.Value(k);
            double                       jwf = jSD->FirstSpineParam();
            jwf                              = ChFi3d_InPeriod(jwf, wfp, wlp, tolesp);
            double kwf                       = kSD->FirstSpineParam();
            kwf                              = ChFi3d_InPeriod(kwf, wfp, wlp, tolesp);
            if (kwf < jwf)
            {
              LSD.SetValue(j, kSD);
              LSD.SetValue(k, jSD);
            }
          }
        }
      }
      NCollection_List<int> li;
      for (int j = 1; j <= LSD.Length(); j++)
      {
        occ::handle<ChFiDS_SurfData>& curSD = LSD.ChangeValue(j);
        if (Simul)
        {
          SimulKPart(curSD);
        }
        SeqSurf.Append(curSD);
        if (!Simul)
        {
          li.Append(curSD->Surf());
        }
        WFirst = LSD.Value(j)->FirstSpineParam();
        WLast  = LSD.Value(j)->LastSpineParam();
        if (Spine->IsPeriodic())
        {
          WFirst = ChFi3d_InPeriod(WFirst, WStartPeriodic, WEndPeriodic, tolesp);
          WLast  = ChFi3d_InPeriod(WLast, WStartPeriodic, WEndPeriodic, tolesp);
          if (WLast <= WFirst + tolesp)
          {
            WLast += Spine->Period();
          }
        }
        TgtKP(LSD.Value(j), Spine, iedge, true, PFirst, TFirst);
        TgtKP(LSD.Value(j), Spine, iedge, false, PLast, TLast);

        // Determine the sections to approximate
        if (!YaKPart)
        {
          if (Spine->IsPeriodic())
          {
            WStartPeriodic = WFirst;
            WEndPeriodic   = WStartPeriodic + Spine->Period();
            WLast          = ElCLib::InPeriod(WLast, WStartPeriodic, WEndPeriodic);
            if (WLast <= WFirst + tolesp)
            {
              WLast += Spine->Period();
            }
            PEndPeriodic = PFirst;
            TEndPeriodic = TFirst;
            Spine->SetFirstParameter(WStartPeriodic);
            Spine->SetLastParameter(WEndPeriodic);
          }
          else if (!intf || (iedge > 1))
          {
            // start section -> first KPart: the spine extended at its start; the piece laid only where it
            // has a length - a stopped end is not extended, and an arc alone between its stops is one KPart from its
            // first parameter, so an elspine of no length laid there is walked and fails ("Path failed"), as the
            // section between two KPart and the last are checked
            Spine->SetFirstTgt(std::min(0., WFirst));
            if (WFirst - CurrentHE->FirstParameter() > tolesp)
            {
              CurrentHE->LastParameter(WFirst);
              CurrentHE->SetLastPointAndTgt(PFirst, TFirst);
              Spine->AppendElSpine(CurrentHE);
              CurrentHE->ChangeNext() = LSD.Value(j);
              CurrentHE               = new ChFiDS_ElSpine();

              CurrentOffsetHE->LastParameter(WFirst);
              CurrentOffsetHE->SetLastPointAndTgt(PFirst, TFirst);
              Spine->AppendOffsetElSpine(CurrentOffsetHE);
              CurrentOffsetHE->ChangeNext() = LSD.Value(j);
              CurrentOffsetHE               = new ChFiDS_ElSpine();
            }
          }
          CurrentHE->FirstParameter(WLast);
          CurrentHE->SetFirstPointAndTgt(PLast, TLast);
          CurrentHE->ChangePrevious() = LSD.Value(j);
          CurrentOffsetHE->FirstParameter(WLast);
          CurrentOffsetHE->SetFirstPointAndTgt(PLast, TLast);
          CurrentOffsetHE->ChangePrevious() = LSD.Value(j);
          YaKPart                           = true;
        }
        else
        {
          if (WFirst - CurrentHE->FirstParameter() > tolesp)
          {
            // section between two KPart
            CurrentHE->LastParameter(WFirst);
            CurrentHE->SetLastPointAndTgt(PFirst, TFirst);
            Spine->AppendElSpine(CurrentHE);
            CurrentHE->ChangeNext() = LSD.Value(j);
            CurrentHE               = new ChFiDS_ElSpine();

            CurrentOffsetHE->LastParameter(WFirst);
            CurrentOffsetHE->SetLastPointAndTgt(PFirst, TFirst);
            Spine->AppendOffsetElSpine(CurrentOffsetHE);
            CurrentOffsetHE->ChangeNext() = LSD.Value(j);
            CurrentOffsetHE               = new ChFiDS_ElSpine();
          }
          CurrentHE->FirstParameter(WLast);
          CurrentHE->SetFirstPointAndTgt(PLast, TLast);
          CurrentHE->ChangePrevious() = LSD.Value(j);
          CurrentOffsetHE->FirstParameter(WLast);
          CurrentOffsetHE->SetFirstPointAndTgt(PLast, TLast);
          CurrentOffsetHE->ChangePrevious() = LSD.Value(j);
        }
      }
      if (!li.IsEmpty())
      {
        myEVIMap.Bind(Spine->Edges(iedge), li);
      }
    }
  }

  if (!intl || (iedgelastkpart < Spine->NbEdges()))
  {
    // section last KPart(or start of the spine) -> End of the spine.
    // update of the extension.

    if (Spine->IsPeriodic())
    {
      if (WEndPeriodic - WLast > tolesp)
      {
        CurrentHE->LastParameter(WEndPeriodic);
        CurrentHE->SetLastPointAndTgt(PEndPeriodic, TEndPeriodic);
        if (!YaKPart)
        {
          CurrentHE->SetPeriodic(true);
        }
        Spine->AppendElSpine(CurrentHE);

        CurrentOffsetHE->LastParameter(WEndPeriodic);
        CurrentOffsetHE->SetLastPointAndTgt(PEndPeriodic, TEndPeriodic);
        if (!YaKPart)
        {
          CurrentOffsetHE->SetPeriodic(true);
        }
        Spine->AppendOffsetElSpine(CurrentOffsetHE);
      }
    }
    else
    {
      Spine->D1(Spine->LastParameter(), PLast, TLast);
      Spine->SetLastTgt(std::max(Spine->LastParameter(Spine->NbEdges()), WLast));
      if (Spine->LastParameter() - WLast > tolesp)
      {
        CurrentHE->LastParameter(Spine->LastParameter());
        CurrentHE->SetLastPointAndTgt(PLast, TLast);
        Spine->AppendElSpine(CurrentHE);

        CurrentOffsetHE->LastParameter(Spine->LastParameter());
        CurrentOffsetHE->SetLastPointAndTgt(PLast, TLast);
        Spine->AppendOffsetElSpine(CurrentOffsetHE);
      }
    }
  }

  NCollection_List<occ::handle<ChFiDS_ElSpine>>&          ll = Spine->ChangeElSpines();
  NCollection_List<occ::handle<ChFiDS_ElSpine>>::Iterator ILES(ll);
  for (; ILES.More(); ILES.Next())
  {
    ChFi3d_PerformElSpine(ILES.ChangeValue(), Spine, myConti, tolesp);
  }
  // The laws were laid when each elspine was appended, before it had its curve; laid again now,
  // the abscissa of every radius becomes the parameter of the elspine at the same point.
  occ::handle<ChFiDS_FilSpine> aFilSpine = occ::down_cast<ChFiDS_FilSpine>(Spine);
  if (!aFilSpine.IsNull())
  {
    aFilSpine->UpdateLaws();
  }
  if (Spine->Mode() == ChFiDS_ConstThroatWithPenetrationChamfer)
  {
    NCollection_List<occ::handle<ChFiDS_ElSpine>>& offsetll = Spine->ChangeOffsetElSpines();
    for (ILES.Initialize(offsetll); ILES.More(); ILES.Next())
    {
      ChFi3d_PerformElSpine(ILES.ChangeValue(), Spine, myConti, tolesp, true);
    }
  }
  Spine->SplitDone(true);
}

static double ChFi3d_BoxDiag(const Bnd_Box& box)
{
  double a, b, c, d, e, f;
  box.Get(a, b, c, d, e, f);
  d -= a;
  e -= b;
  f -= c;
  d *= d;
  e *= e;
  f *= f;
  double diag = sqrt(d + e + f);
  return diag;
}

//=================================================================================================

void ChFi3d_Builder::PerformSetOfKGen(occ::handle<ChFiDS_Stripe>& Stripe, const bool Simul)
{
  occ::handle<BRepTopAdaptor_TopolTool>                   It1   = new BRepTopAdaptor_TopolTool();
  occ::handle<BRepTopAdaptor_TopolTool>                   It2   = new BRepTopAdaptor_TopolTool();
  occ::handle<ChFiDS_Spine>&                              Spine = Stripe->ChangeSpine();
  NCollection_List<occ::handle<ChFiDS_ElSpine>>&          ll    = Spine->ChangeElSpines();
  NCollection_List<occ::handle<ChFiDS_ElSpine>>::Iterator ILES(ll);
  for (; ILES.More(); ILES.Next())
  {
    PerformSetOfSurfOnElSpine(ILES.Value(), Stripe, It1, It2, Simul);
  }
  if (!Simul)
  {
    TopOpeBRepDS_DataStructure&                                       DStr = myDS->ChangeDS();
    occ::handle<NCollection_HSequence<occ::handle<ChFiDS_SurfData>>>& HData =
      Stripe->ChangeSetOfSurfData();
    NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& SeqSurf  = HData->ChangeSequence();
    int                                                 len      = SeqSurf.Length();
    int                                                 last     = len, i;
    bool                                                periodic = Spine->IsPeriodic();
    if (periodic)
    {
      last++;
    }
    // It is attempted to reprocess the squares that bore.
    for (i = 1; i <= len; i++)
    {
      occ::handle<ChFiDS_SurfData>& cursd = SeqSurf.ChangeValue(i);
      bool                          tw1   = cursd->TwistOnS1();
      bool                          tw2   = cursd->TwistOnS2();
      occ::handle<ChFiDS_SurfData>  prevsd, nextsd;
      int                           iprev = i - 1;
      if (iprev == 0)
      {
        if (periodic)
        {
          iprev = len;
        }
      }
      int inext = i + 1;
      if (inext > len)
      {
        if (periodic)
        {
          inext = 1;
        }
        else
        {
          inext = 0;
        }
      }

      // For the moment only the surfaces where the twist is
      // detected at the path are corrected, it is necessary to control
      // more subtly the ugly traces (size, curvature, inflexion... )
      if (!tw1 && !tw2)
      {
        continue;
      }

      // It is decided (fairly at random) if the extended surface is ready for the filling.
      ChFiDS_FaceInterference& intf1       = cursd->ChangeInterferenceOnS1();
      ChFiDS_FaceInterference& intf2       = cursd->ChangeInterferenceOnS2();
      int                      cursurf1    = cursd->IndexOfS1();
      int                      cursurf2    = cursd->IndexOfS2();
      ChFiDS_CommonPoint&      cpd1        = cursd->ChangeVertexFirstOnS1();
      ChFiDS_CommonPoint&      cpd2        = cursd->ChangeVertexFirstOnS2();
      ChFiDS_CommonPoint&      cpf1        = cursd->ChangeVertexLastOnS1();
      ChFiDS_CommonPoint&      cpf2        = cursd->ChangeVertexLastOnS2();
      const gp_Pnt&            pd1         = cpd1.Point();
      const gp_Pnt&            pd2         = cpd2.Point();
      const gp_Pnt&            pf1         = cpf1.Point();
      const gp_Pnt&            pf2         = cpf2.Point();
      double                   ddeb        = pd1.Distance(pd2);
      double                   dfin        = pf1.Distance(pf2);
      double                   don1        = pd1.Distance(pf1);
      double                   don2        = pd2.Distance(pf2);
      bool                     possibleon1 = (don1 < 2 * (ddeb + dfin));
      bool                     possibleon2 = (don2 < 2 * (ddeb + dfin));
      if ((tw1 && !possibleon1) || (tw2 && !possibleon2))
      {
        Spine->SetErrorStatus(ChFiDS_TwistedSurface);
        throw Standard_Failure("adjustment by reprocessing the non-written points");
      }

      // It is checked if there are presentable neighbors
      bool yaprevon1 = false, yaprevon2 = false;
      bool samesurfon1 = false, samesurfon2 = false;
      if (iprev)
      {
        prevsd      = SeqSurf.ChangeValue(iprev);
        yaprevon1   = !prevsd->TwistOnS1();
        samesurfon1 = (prevsd->IndexOfS1() == cursurf1);
        yaprevon2   = !prevsd->TwistOnS2();
        samesurfon2 = (prevsd->IndexOfS2() == cursurf2);
      }
      bool yanexton1 = false, yanexton2 = false;
      if (inext)
      {
        nextsd    = SeqSurf.ChangeValue(inext);
        yanexton1 = !nextsd->TwistOnS1();
        if (samesurfon1)
        {
          samesurfon1 = (nextsd->IndexOfS1() == cursurf1);
        }
        yanexton2 = !nextsd->TwistOnS2();
        if (samesurfon2)
        {
          samesurfon2 = (nextsd->IndexOfS2() == cursurf2);
        }
      }
      // A contour of filling is constructed
      occ::handle<Geom2d_Curve>        PC1 = intf1.PCurveOnFace();
      occ::handle<Geom2d_Curve>        PC2 = intf2.PCurveOnFace();
      occ::handle<BRepAdaptor_Surface> S1  = new BRepAdaptor_Surface();
      TopoDS_Face                      F1  = TopoDS::Face(DStr.Shape(cursurf1));
      S1->Initialize(F1);
      occ::handle<BRepAdaptor_Surface> S2 = new BRepAdaptor_Surface();
      TopoDS_Face                      F2 = TopoDS::Face(DStr.Shape(cursurf2));
      S2->Initialize(F2);
      occ::handle<GeomFill_Boundary> Bdeb, Bfin, Bon1, Bon2;
      bool                           pointuon1 = false, pointuon2 = false;
      if (tw1)
      {
        if (!yaprevon1 || !yanexton1)
        {
          Spine->SetErrorStatus(ChFiDS_TwistedSurface);
          throw Standard_Failure("adjustment by reprocessing the non-written points: no neighbor");
        }
        ChFiDS_FaceInterference& previntf1 = prevsd->ChangeInterferenceOnS1();
        ChFiDS_FaceInterference& nextintf1 = nextsd->ChangeInterferenceOnS1();
        double                   prevpar1  = previntf1.LastParameter();
        double                   nextpar1  = nextintf1.FirstParameter();
        if (samesurfon1)
        {
          // It is checked if it is possible to intersect traces of neighbors
          // to create a sharp end.
          occ::handle<Geom2d_Curve> pcprev1 = previntf1.PCurveOnFace();
          occ::handle<Geom2d_Curve> pcnext1 = nextintf1.PCurveOnFace();
          double                    nprevpar1, nnextpar1;
          gp_Pnt2d                  p2d;
          //  Modified by Sergey KHROMOV - Wed Feb  5 12:03:17 2003 Begin
          // 	  if(ChFi3d_IntTraces(prevsd,prevpar1,nprevpar1,1,1,
          // 			      nextsd,nextpar1,nnextpar1,1,-1,p2d)){
          if (ChFi3d_IntTraces(prevsd,
                               prevpar1,
                               nprevpar1,
                               1,
                               1,
                               nextsd,
                               nextpar1,
                               nnextpar1,
                               1,
                               -1,
                               p2d,
                               false,
                               true))
          {
            //  Modified by Sergey KHROMOV - Wed Feb  5 12:03:17 2003 End
            previntf1.SetLastParameter(nprevpar1);
            nextintf1.SetFirstParameter(nnextpar1);
            pointuon1 = true;
            PC1.Nullify();
          }
          else
          {
            gp_Pnt2d pdeb1, pfin1;
            gp_Vec2d vdeb1, vfin1;
            pcprev1->D1(prevpar1, pdeb1, vdeb1);
            pcnext1->D1(nextpar1, pfin1, vfin1);
            Bon1 = ChFi3d_mkbound(S1, PC1, -1, pdeb1, vdeb1, 1, pfin1, vfin1, tolapp3d, 2.e-4);
          }
        }
        else
        {
          // here the base is on 3D tangents of neighbors.
          const occ::handle<Geom_Curve>& c3dprev1 = DStr.Curve(previntf1.LineIndex()).Curve();
          const occ::handle<Geom_Curve>& c3dnext1 = DStr.Curve(nextintf1.LineIndex()).Curve();
          gp_Pnt                         Pdeb1, Pfin1;
          gp_Vec                         Vdeb1, Vfin1;
          c3dprev1->D1(prevpar1, Pdeb1, Vdeb1);
          c3dnext1->D1(nextpar1, Pfin1, Vfin1);
          gp_Pnt2d pdeb1, pfin1;
          double   pardeb1 = intf1.FirstParameter();
          double   parfin1 = intf1.LastParameter();
          pdeb1            = PC1->Value(pardeb1);
          pfin1            = PC1->Value(parfin1);
          Bon1 = ChFi3d_mkbound(S1, PC1, -1, pdeb1, Vdeb1, 1, pfin1, Vfin1, tolapp3d, 2.e-4);
        }
      }
      else
      {
        Bon1 = ChFi3d_mkbound(S1, PC1, tolapp3d, 2.e-4);
      }
      if (tw2)
      {
        if (!yaprevon2 || !yanexton2)
        {
          throw Standard_Failure("adjustment by reprocessing the non-written points: no neighbor");
        }
        ChFiDS_FaceInterference& previntf2 = prevsd->ChangeInterferenceOnS2();
        ChFiDS_FaceInterference& nextintf2 = nextsd->ChangeInterferenceOnS2();
        double                   prevpar2  = previntf2.LastParameter();
        double                   nextpar2  = nextintf2.FirstParameter();
        if (samesurfon2)
        {
          // It is checked if it is possible to intersect traces of neighbors
          // to create a sharp end.
          occ::handle<Geom2d_Curve> pcprev2 = previntf2.PCurveOnFace();
          occ::handle<Geom2d_Curve> pcnext2 = nextintf2.PCurveOnFace();
          double                    nprevpar2, nnextpar2;
          gp_Pnt2d                  p2d;
          //  Modified by Sergey KHROMOV - Wed Feb  5 12:03:17 2003 Begin
          // 	  if(ChFi3d_IntTraces(prevsd,prevpar2,nprevpar2,2,1,
          // 			      nextsd,nextpar2,nnextpar2,2,-1,p2d)){
          if (ChFi3d_IntTraces(prevsd,
                               prevpar2,
                               nprevpar2,
                               2,
                               1,
                               nextsd,
                               nextpar2,
                               nnextpar2,
                               2,
                               -1,
                               p2d,
                               false,
                               true))
          {
            //  Modified by Sergey KHROMOV - Wed Feb  5 12:03:17 2003 End
            previntf2.SetLastParameter(nprevpar2);
            nextintf2.SetFirstParameter(nnextpar2);
            pointuon2 = true;
            PC2.Nullify();
          }
          else
          {
            gp_Pnt2d pdeb2, pfin2;
            gp_Vec2d vdeb2, vfin2;
            pcprev2->D1(prevpar2, pdeb2, vdeb2);
            pcnext2->D1(nextpar2, pfin2, vfin2);
            Bon2 = ChFi3d_mkbound(S2, PC2, -1, pdeb2, vdeb2, 1, pfin2, vfin2, tolapp3d, 2.e-4);
          }
        }
        else
        {
          // here the base is on 3D tangents of neighbors.
          const occ::handle<Geom_Curve>& c3dprev2 = DStr.Curve(previntf2.LineIndex()).Curve();
          const occ::handle<Geom_Curve>& c3dnext2 = DStr.Curve(nextintf2.LineIndex()).Curve();
          gp_Pnt                         Pdeb2, Pfin2;
          gp_Vec                         Vdeb2, Vfin2;
          c3dprev2->D1(prevpar2, Pdeb2, Vdeb2);
          c3dnext2->D1(nextpar2, Pfin2, Vfin2);
          gp_Pnt2d pdeb2, pfin2;
          double   pardeb2 = intf2.FirstParameter();
          double   parfin2 = intf2.LastParameter();
          pdeb2            = PC2->Value(pardeb2);
          pfin2            = PC2->Value(parfin2);
          Bon2 = ChFi3d_mkbound(S2, PC2, -1, pdeb2, Vdeb2, 1, pfin2, Vfin2, tolapp3d, 2.e-4);
        }
      }
      else
      {
        Bon2 = ChFi3d_mkbound(S2, PC2, tolapp3d, 2.e-4);
      }
      // The parameters of neighbor traces are updated, so
      // straight lines uv are pulled.
      const occ::handle<Geom_Surface>& sprev     = DStr.Surface(prevsd->Surf()).Surface();
      const occ::handle<Geom_Surface>& snext     = DStr.Surface(nextsd->Surf()).Surface();
      ChFiDS_FaceInterference&         previntf1 = prevsd->ChangeInterferenceOnS1();
      ChFiDS_FaceInterference&         nextintf1 = nextsd->ChangeInterferenceOnS1();
      ChFiDS_FaceInterference&         previntf2 = prevsd->ChangeInterferenceOnS2();
      ChFiDS_FaceInterference&         nextintf2 = nextsd->ChangeInterferenceOnS2();
      occ::handle<Geom2d_Curve>        pcsprev1  = previntf1.PCurveOnSurf();
      occ::handle<Geom2d_Curve>        pcsnext1  = nextintf1.PCurveOnSurf();
      double                           prevpar1  = previntf1.LastParameter();
      double                           nextpar1  = nextintf1.FirstParameter();
      occ::handle<Geom2d_Curve>        pcsprev2  = previntf2.PCurveOnSurf();
      occ::handle<Geom2d_Curve>        pcsnext2  = nextintf2.PCurveOnSurf();
      double                           prevpar2  = previntf2.LastParameter();
      double                           nextpar2  = nextintf2.FirstParameter();
      gp_Pnt2d                         pdebs1    = pcsprev1->Value(prevpar1);
      gp_Pnt2d                         pdebs2    = pcsprev2->Value(prevpar2);
      gp_Pnt2d                         pfins1    = pcsnext1->Value(nextpar1);
      gp_Pnt2d                         pfins2    = pcsnext2->Value(nextpar2);
      Bdeb = ChFi3d_mkbound(sprev, pdebs1, pdebs2, tolapp3d, 2.e-4);
      Bfin = ChFi3d_mkbound(snext, pfins1, pfins2, tolapp3d, 2.e-4);

      GeomFill_ConstrainedFilling fil(11, 20);
      if (pointuon1)
      {
        fil.Init(Bon2, Bfin, Bdeb, true);
      }
      else if (pointuon2)
      {
        fil.Init(Bon1, Bfin, Bdeb, true);
      }
      else
      {
        fil.Init(Bon1, Bfin, Bon2, Bdeb, true);
      }

      ChFi3d_ReparamPcurv(0., 1., PC1);
      ChFi3d_ReparamPcurv(0., 1., PC2);
      occ::handle<Geom_Surface> newsurf = fil.Surface();
      if (pointuon1)
      {
        newsurf->VReverse(); // we return to direction 1 from  2;
        done = CompleteData(cursd,
                            newsurf,
                            S1,
                            PC1,
                            S2,
                            PC2,
                            F2.Orientation(),
                            false,
                            false,
                            false,
                            false,
                            false);
        cursd->ChangeIndexOfS1(0);
      }
      else
      {
        done = CompleteData(cursd,
                            newsurf,
                            S1,
                            PC1,
                            S2,
                            PC2,
                            F1.Orientation(),
                            true,
                            false,
                            false,
                            false,
                            false);
        if (pointuon2)
        {
          cursd->ChangeIndexOfS2(0);
        }
      }
      if (tw1)
      {
        prevsd->ChangeVertexLastOnS1().SetPoint(cpd1.Point());
        nextsd->ChangeVertexFirstOnS1().SetPoint(cpf1.Point());
      }
      if (tw2)
      {
        prevsd->ChangeVertexLastOnS2().SetPoint(cpd2.Point());
        nextsd->ChangeVertexFirstOnS2().SetPoint(cpf2.Point());
      }
    }
    // The tolerance of points is updated.
    for (i = 1; i < last; i++)
    {
      int                           j = i % len + 1;
      int                           curs1, curs2;
      int                           nexts1, nexts2;
      occ::handle<ChFiDS_SurfData>& cursd  = SeqSurf.ChangeValue(i);
      occ::handle<ChFiDS_SurfData>& nextsd = SeqSurf.ChangeValue(j);
      ChFiDS_CommonPoint&           curp1  = cursd->ChangeVertexLastOnS1();
      ChFiDS_CommonPoint&           nextp1 = nextsd->ChangeVertexFirstOnS1();
      if (cursd->IsOnCurve1())
      {
        curs1 = cursd->IndexOfC1();
      }
      else
      {
        curs1 = cursd->IndexOfS1();
      }
      if (cursd->IsOnCurve2())
      {
        curs2 = cursd->IndexOfC2();
      }
      else
      {
        curs2 = cursd->IndexOfS2();
      }
      double              tol1   = std::max(curp1.Tolerance(), nextp1.Tolerance());
      ChFiDS_CommonPoint& curp2  = cursd->ChangeVertexLastOnS2();
      ChFiDS_CommonPoint& nextp2 = nextsd->ChangeVertexFirstOnS2();
      double              tol2   = std::max(curp2.Tolerance(), nextp2.Tolerance());
      if (nextsd->IsOnCurve1())
      {
        nexts1 = nextsd->IndexOfC1();
      }
      else
      {
        nexts1 = nextsd->IndexOfS1();
      }
      if (nextsd->IsOnCurve2())
      {
        nexts2 = nextsd->IndexOfC2();
      }
      else
      {
        nexts2 = nextsd->IndexOfS2();
      }

      if (!curp1.IsOnArc() && nextp1.IsOnArc())
      {
        curp1 = nextp1;
        if ((curs1 == nexts1) && !nextsd->IsOnCurve1())
        {
          // Case when it is not possible to pass along the border without leaving
          ChangeTransition(nextp1, curp1, nexts1, myDS);
        }
      }
      else if (curp1.IsOnArc() && !nextp1.IsOnArc())
      {
        nextp1 = curp1;
        if ((curs1 == nexts1) && !cursd->IsOnCurve1())
        {
          ChangeTransition(curp1, nextp1, curs1, myDS);
        }
      }

      if (!curp2.IsOnArc() && nextp2.IsOnArc())
      {
        curp2 = nextp2;
        if ((curs2 == nexts2) && !nextsd->IsOnCurve2())
        {
          ChangeTransition(nextp2, curp2, curs2, myDS);
        }
      }
      else if (curp2.IsOnArc() && !nextp2.IsOnArc())
      {
        nextp2 = curp2;
        if ((curs2 == nexts2) && !cursd->IsOnCurve2())
        {
          ChangeTransition(curp2, nextp2, curs2, myDS);
        }
      }

      // two pieces rolling on one edge of an obstacle - a run-out cut where the other side crosses
      // the seam of its face - meet inside the stretch of that edge they eat: their common point
      // is no end of it, else the edge is cut there once for each piece and a face of no area is
      // left between the cuts (the foot of a boss whose seam stands inside the run-out)
      ChFi3d_InsideTheEdgeRolledOn(DStr, cursd, nextsd, curp1, nextp1, 1);
      ChFi3d_InsideTheEdgeRolledOn(DStr, cursd, nextsd, curp2, nextp2, 2);

      curp1.SetTolerance(tol1);
      nextp1.SetTolerance(tol1);
      curp2.SetTolerance(tol2);
      nextp2.SetTolerance(tol2);

      Bnd_Box b1, b2;
      if (curp1.IsOnArc())
      {
        ChFi3d_EnlargeBox(curp1.Arc(), myEFMap(curp1.Arc()), curp1.ParameterOnArc(), b1);
      }
      if (curp2.IsOnArc())
      {
        ChFi3d_EnlargeBox(curp2.Arc(), myEFMap(curp2.Arc()), curp2.ParameterOnArc(), b2);
      }
      occ::handle<ChFiDS_Stripe> bidst;
      ChFi3d_EnlargeBox(DStr, bidst, cursd, b1, b2, false);
      ChFi3d_EnlargeBox(DStr, bidst, nextsd, b1, b2, true);
      tol1 = ChFi3d_BoxDiag(b1);
      tol2 = ChFi3d_BoxDiag(b2);
      curp1.SetTolerance(tol1);
      nextp1.SetTolerance(tol1);
      curp2.SetTolerance(tol2);
      nextp2.SetTolerance(tol2);
    }
    // The connections edge/new faces are updated.
    for (ILES.Initialize(ll); ILES.More(); ILES.Next())
    {
      const occ::handle<ChFiDS_ElSpine>& curhels = ILES.Value();
      double                             WF      = curhels->FirstParameter();
      double                             WL      = curhels->LastParameter();
      int                                IF, IL;
      double                             nwf = WF, nwl = WL;
      double                             period = 0.;
      int                                nbed   = Spine->NbEdges();
      if (periodic)
      {
        period = Spine->Period();
        nwf    = ElCLib::InPeriod(WF, -tolesp, period - tolesp);
        IF     = Spine->Index(nwf, true);
        nwl    = ElCLib::InPeriod(WL, tolesp, period + tolesp);
        IL     = Spine->Index(nwl, false);
        if (nwl < nwf + tolesp)
        {
          IL += nbed;
        }
      }
      else
      {
        IF = Spine->Index(WF, true);
        IL = Spine->Index(WL, false);
      }
      if (IF == IL)
      {
        // fast processing
        int IFloc = IF;
        if (periodic)
        {
          IFloc = (IF - 1) % nbed + 1;
        }
        const TopoDS_Edge& Ej = Spine->Edges(IFloc);
        for (i = 1; i <= len; i++)
        {
          occ::handle<ChFiDS_SurfData>& cursd = SeqSurf.ChangeValue(i);
          double                        fp    = cursd->FirstSpineParam();
          double                        lp    = cursd->LastSpineParam();
          if (lp < WF + tolesp || fp > WL - tolesp)
          {
            continue;
          }
          if (!myEVIMap.IsBound(Ej))
          {
            NCollection_List<int> li;
            myEVIMap.Bind(Ej, li);
          }
          myEVIMap.ChangeFind(Ej).Append(cursd->Surf());
        }
      }
      else if (IF < IL)
      {
        NCollection_Array1<double> wv(IF, IL - 1);
        for (i = IF; i < IL; i++)
        {
          int iloc = i;
          if (periodic)
          {
            iloc = (i - 1) % nbed + 1;
          }
          double wi = Spine->LastParameter(iloc);
          if (periodic)
          {
            wi = ElCLib::InPeriod(wi, WF, WF + period);
          }
          gp_Pnt              pv = Spine->Value(wi);
          Extrema_LocateExtPC ext(pv, *curhels, wi, 1.e-8);
          wv(i) = wi;
          if (ext.IsDone())
          {
            wv(i) = ext.Point().Parameter();
          }
        }
        for (i = 1; i <= len; i++)
        {
          occ::handle<ChFiDS_SurfData>& cursd = SeqSurf.ChangeValue(i);
          double                        fp    = cursd->FirstSpineParam();
          double                        lp    = cursd->LastSpineParam();
          int                           j;
          int                           jf = 0, jl = 0;
          if (lp < WF + tolesp || fp > WL - tolesp)
          {
            continue;
          }
          for (j = IF; j < IL; j++)
          {
            jf = j;
            if (fp < wv(j) - tolesp)
            {
              break;
            }
          }
          for (j = IF; j < IL; j++)
          {
            jl = j;
            if (lp < wv(j) + tolesp)
            {
              break;
            }
          }
          for (j = jf; j <= jl; j++)
          {
            int jloc = j;
            if (periodic)
            {
              jloc = (j - 1) % nbed + 1;
            }
            const TopoDS_Edge& Ej = Spine->Edges(jloc);
            if (!myEVIMap.IsBound(Ej))
            {
              NCollection_List<int> li;
              myEVIMap.Bind(Ej, li);
            }
            myEVIMap.ChangeFind(Ej).Append(cursd->Surf());
          }
        }
      }
    }
  }
}

//! Both common points of the section at the first or last end of theSD made theVertex, at
//! theParam on the spine: an end run to a point, its tolerance the gap of the section from the
//! vertex or the vertex's own, whichever is larger.
static void ChFi3d_EndAtTheVertex(const occ::handle<ChFiDS_SurfData>& theSD,
                                  const bool                          theIsFirst,
                                  const TopoDS_Vertex&                theVertex,
                                  const double                        theParam,
                                  const double                        theGap)
{
  const gp_Pnt aPV = BRep_Tool::Pnt(theVertex);
  for (int aOnS = 1; aOnS <= 2; aOnS++)
  {
    ChFiDS_CommonPoint& aCV = theSD->ChangeVertex(theIsFirst, aOnS);
    aCV.Reset();
    aCV.SetVertex(theVertex);
    aCV.SetPoint(aPV);
    aCV.SetParameter(theParam);
    aCV.SetTolerance(std::max(theGap, BRep_Tool::Tolerance(theVertex)));
  }
}

//=======================================================================
// function : ChFi3d_EndAtTheFold
// purpose  : AN END ROLLED PAST A SLANTED SIDE ENDS ON THE EDGE OF THE SIDE. The piece rolled on
//            the top edge of a side slanted to a support stops at the fold, where the ball touches
//            the side: its point on that edge is put on the edge, the stretch of the edge it ate
//            ending there, so the corner at the vertex cuts the piece by the side.
//=======================================================================

static void ChFi3d_EndAtTheFold(occ::handle<ChFiDS_Stripe>&       Stripe,
                                const TopOpeBRepDS_DataStructure& DStr,
                                const bool                        theFirst,
                                const bool                        theLast)
{
  if (Stripe->SetOfSurfData().IsNull() || Stripe->SetOfSurfData()->Sequence().IsEmpty())
  {
    return;
  }
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& aSeq =
    Stripe->ChangeSetOfSurfData()->ChangeSequence();
  for (int aSide = 0; aSide < 2; aSide++)
  {
    const bool isFirst = aSide == 0;
    if (!(isFirst ? theFirst : theLast))
    {
      continue;
    }
    const occ::handle<ChFiDS_SurfData>& anEndSD = isFirst ? aSeq.First() : aSeq.Last();
    for (int aOnS = 1; aOnS <= 2; aOnS++)
    {
      const bool onCurve = aOnS == 1 ? anEndSD->IsOnCurve1() : anEndSD->IsOnCurve2();
      if (!onCurve)
      {
        continue;
      }
      const TopoDS_Edge anEdge =
        TopoDS::Edge(DStr.Shape(aOnS == 1 ? anEndSD->IndexOfC1() : anEndSD->IndexOfC2()));
      ChFiDS_CommonPoint& anEnd = anEndSD->ChangeVertex(isFirst, aOnS);
      // where the stretch began on the edge: the start of the first of the pieces rolled on it, a
      // seam of the other face cutting the stretch in pieces whose common points are on no arc
      // (ChFi3d_InsideTheEdgeRolledOn)
      const int anOnCurve = aOnS == 1 ? anEndSD->IndexOfC1() : anEndSD->IndexOfC2();
      int       aFrom     = isFirst ? 1 : aSeq.Length();
      for (int aNext = isFirst ? 2 : aSeq.Length() - 1; aNext >= 1 && aNext <= aSeq.Length();
           aNext += isFirst ? 1 : -1)
      {
        const occ::handle<ChFiDS_SurfData>& aSD = aSeq(aNext);
        const bool aSame = aOnS == 1 ? aSD->IsOnCurve1() && aSD->IndexOfC1() == anOnCurve
                                     : aSD->IsOnCurve2() && aSD->IndexOfC2() == anOnCurve;
        if (!aSame || aSeq(aFrom)->Vertex(!isFirst, aOnS).IsOnArc())
        {
          break;
        }
        aFrom = aNext;
      }
      const ChFiDS_CommonPoint& aStart = aSeq(aFrom)->Vertex(!isFirst, aOnS);
      // the edge is the one the piece rolled on from where it began on it, to the end vertex
      const TopoDS_Vertex aVertex =
        isFirst ? Stripe->Spine()->FirstVertex() : Stripe->Spine()->LastVertex();
      bool aThrough = false;
      for (TopExp_Explorer aVx(anEdge, TopAbs_VERTEX); aVx.More() && !aThrough; aVx.Next())
      {
        aThrough = aVx.Current().IsSame(aVertex);
      }
      if (anEdge.IsNull() || anEnd.IsOnArc() || !aThrough || !aStart.IsOnArc()
          || !aStart.Arc().IsSame(anEdge))
      {
        continue;
      }
      double                        aFirstPrm = 0.0, aLastPrm = 0.0;
      const occ::handle<Geom_Curve> aCurve = BRep_Tool::Curve(anEdge, aFirstPrm, aLastPrm);
      if (aCurve.IsNull())
      {
        continue;
      }
      GeomAPI_ProjectPointOnCurve aProject(anEnd.Point(), aCurve, aFirstPrm, aLastPrm);
      if (aProject.NbPoints() < 1 || aProject.LowerDistance() > RUN_OUT_REACH)
      {
        continue;
      }
      // the stretch the piece ate ends here; the transition on the edge tells the side of the edge
      // the piece stands on, the same along it as where it began on the edge (the reverse leaves
      // both sides of a plate at 37 deg not sound)
      const TopAbs_Orientation aTransition = aStart.TransitionOnArc();
      anEnd.SetArc(std::max(anEnd.Tolerance(), aProject.LowerDistance()),
                   anEdge,
                   aProject.LowerDistanceParameter(),
                   aTransition);
    }
  }
}

//=======================================================================
// function : ChFi3d_EndRanOutToPoint
// purpose  : AN END RUN OUT ALONG AN EDGE ENDS AT ITS VERTEX. A rounding rolling on the edge a side
//            meets its other support along comes to a width of nothing at the vertex where the edge
//            touches that support, short of it by the approximation (1e-3 at R2 on a foot of a boss
//            whose plate side is tangent to it): both common points of its end become the vertex,
//            and the end is singular, not a corner of a face.
//=======================================================================

static void ChFi3d_EndRanOutToPoint(occ::handle<ChFiDS_Stripe>& Stripe,
                                    const bool                  theRanFirst,
                                    const bool                  theRanLast)
{
  const occ::handle<ChFiDS_Spine>& sp = Stripe->Spine();
  if (sp.IsNull() || sp->IsPeriodic() || Stripe->SetOfSurfData().IsNull())
  {
    return;
  }
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& aSeq =
    Stripe->ChangeSetOfSurfData()->ChangeSequence();
  if (aSeq.IsEmpty())
  {
    return;
  }
  for (int aSide = 0; aSide < 2; aSide++)
  {
    const bool                          isFirst = aSide == 0;
    const occ::handle<ChFiDS_SurfData>& aEndSD  = isFirst ? aSeq.First() : aSeq.Last();
    const TopoDS_Vertex                 aVtx    = isFirst ? sp->FirstVertex() : sp->LastVertex();
    if (!(isFirst ? theRanFirst : theRanLast))
    {
      continue;
    }
    const gp_Pnt aPV  = BRep_Tool::Pnt(aVtx);
    const double aGap = std::max(aPV.Distance(aEndSD->Vertex(isFirst, 1).Point()),
                                 aPV.Distance(aEndSD->Vertex(isFirst, 2).Point()));
    ChFi3d_EndAtTheVertex(aEndSD, isFirst, aVtx, aEndSD->Vertex(isFirst, 1).Parameter(), aGap);
  }
}

//=======================================================================
// function : ChFi3d_EndStoppedAtPoint
// purpose  : A STOPPED END RUN OUT TO A POINT. Where the spine stops though its tangent chain goes on, the faces go
//            on past the vertex: the walking runs along the elspine carried 1 % past the spine and reads the law of
//            the radius there past its last abscissa. A law brought to zero at the vertex makes the section a point
//            on the vertex, but the stripe ends past it (on the tee of R5 rounded R2 to zero, spine 0..9.5505, stripe
//            to 9.646, 2.3e-3 wide at its end), so the corner takes it for a full end and fails. The stripe is cut at
//            the vertex where its section is a point there: what lies past is dropped, both common points become the
//            vertex, and the end is singular.
//=======================================================================

static void ChFi3d_EndStoppedAtPoint(occ::handle<ChFiDS_Stripe>& Stripe,
                                     TopOpeBRepDS_DataStructure& DStr,
                                     const double                tolesp,
                                     const double                tol3d)
{
  const occ::handle<ChFiDS_Spine>& sp = Stripe->Spine();
  if (sp.IsNull() || sp->IsPeriodic() || Stripe->SetOfSurfData().IsNull())
  {
    return;
  }
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& aSeq = Stripe->ChangeSetOfSurfData()->ChangeSequence();
  for (int aSide = 0; aSide < 2; aSide++)
  {
    const bool isFirst = aSide == 0;
    if (!sp->IsStoppedExtremity(isFirst) || aSeq.IsEmpty())
    {
      continue;
    }
    const double aEnd = isFirst ? sp->FirstParameter(1) : sp->LastParameter(sp->NbEdges());
    // the piece that holds the vertex: the last reaching it, from the end it stops at
    int aK = 0;
    for (int k = 1; k <= aSeq.Length(); k++)
    {
      const int j = isFirst ? aSeq.Length() + 1 - k : k;
      if (isFirst ? aSeq.Value(j)->FirstSpineParam() <= aEnd + tolesp
                  : aSeq.Value(j)->LastSpineParam() >= aEnd - tolesp)
      {
        aK = j;
        break;
      }
    }
    if (aK == 0)
    {
      continue;
    }
    const occ::handle<ChFiDS_SurfData>& aSD   = aSeq.Value(aK);
    const occ::handle<Geom_Surface>&    aSurf = DStr.Surface(aSD->Surf()).Surface();
    // only a surface the walking approximated runs out: its v is the walking's parameter and its u spans the section.
    // A surface of a particular case (a cylinder between two planes) lies in the data untrimmed, u over the whole
    // turn: its two ends in u meet at every v, and read so every such stripe stopped at a vertex was taken run out
    if (occ::down_cast<Geom_BSplineSurface>(aSurf).IsNull())
    {
      continue;
    }
    double u0, u1, v0, v1;
    aSurf->Bounds(u0, u1, v0, v1);
    if (aEnd < v0 - tolesp || aEnd > v1 + tolesp)
    {
      continue;
    }
    const double aT = std::min(std::max(aEnd, v0), v1);
    // the section is a point at the vertex, or a full section the walking carried on past it inside
    // faces that go on (a box of 20, its top front edge cut by vertices at 5 and 15 and rounded from
    // R1.5 to R2.5 between them, was walked over 4.9 .. 15.1; both corners then found no arc to end
    // on and failed): the stripe ends there
    const bool aToPoint = aSurf->Value(u0, aT).Distance(aSurf->Value(u1, aT)) <= tol3d;
    const bool aPast    = isFirst ? aSD->FirstSpineParam() < aEnd - tolesp : aSD->LastSpineParam() > aEnd + tolesp;
    if (!aToPoint && !aPast)
    {
      continue;
    }
    if (isFirst)
    {
      for (int k = 1; k < aK; k++)
      {
        aSeq.Remove(1);
      }
    }
    else
    {
      while (aSeq.Length() > aK)
      {
        aSeq.Remove(aSeq.Length());
      }
    }
    const occ::handle<ChFiDS_SurfData>& aEndSD = isFirst ? aSeq.First() : aSeq.Last();
    if (isFirst)
    {
      aEndSD->FirstSpineParam(aT);
      aEndSD->ChangeInterferenceOnS1().SetFirstParameter(aT);
      aEndSD->ChangeInterferenceOnS2().SetFirstParameter(aT);
    }
    else
    {
      aEndSD->LastSpineParam(aT);
      aEndSD->ChangeInterferenceOnS1().SetLastParameter(aT);
      aEndSD->ChangeInterferenceOnS2().SetLastParameter(aT);
    }
    if (!aToPoint)
    {
      // the section across the vertex: its ends inside the faces, the cap laid on it
      for (int aOnS = 1; aOnS <= 2; aOnS++)
      {
        const gp_Pnt2d      aUV = aEndSD->Interference(aOnS).PCurveOnSurf()->Value(aT);
        ChFiDS_CommonPoint& aCP = aEndSD->ChangeVertex(isFirst, aOnS);
        aCP.Reset();
        aCP.SetPoint(aSurf->Value(aUV.X(), aUV.Y()));
        aCP.SetParameter(aT);
        aCP.SetTolerance(tol3d);
      }
      continue;
    }
    const TopoDS_Vertex aVtx = isFirst ? sp->FirstVertex() : sp->LastVertex();
    const gp_Pnt        aPV  = BRep_Tool::Pnt(aVtx);
    const double        aGap =
      std::max(aPV.Distance(aSurf->Value(u0, aT)), aPV.Distance(aSurf->Value(u1, aT)));
    ChFi3d_EndAtTheVertex(aEndSD, isFirst, aVtx, aT, aGap);
  }
}


//=================================================================================================

namespace
{

//! A side of the cap across a stopped end: the face it meets, the curve it meets it along (from the
//! first common point of the cap to its last, on [0, 1]), its curve on that face, and the edge it
//! runs along where it runs along one.
struct ChFi3d_CapSide
{
  TopoDS_Face                 Face;
  occ::handle<Geom_Curve>     Curve;
  occ::handle<Geom2d_Curve>   OnFace;
  TopoDS_Edge                 Along;
  bool                        IsStraight = true;
};

//! The plane a stopped end is cut by: square to the spine through the vertex at the end.
struct ChFi3d_CapCut
{
  gp_Pln Plane;
};

//! The piece theCurve [0, 1] - a curve of space or of a face - reversed where it runs against
//! theForward, and laid again on [0, 1].
template <class BSplineCurve>
static void ChFi3d_LaidTheWay(const occ::handle<BSplineCurve>& theCurve, const bool theForward)
{
  if (theForward)
  {
    return;
  }
  theCurve->Reverse();
  NCollection_Array1<double> aKnots(theCurve->Knots());
  BSplCLib::Reparametrize(0.0, 1.0, aKnots);
  theCurve->SetKnots(aKnots);
}

//! The curve of theCurve [0, 1] on the surface of theFace, by projection, shifted by whole periods
//! into the parameters of the face: a circle laid on [0, 1] as a B-spline stands off its pcurve
//! laid linearly by its angle (5.0e-3 mm on an arc of 0.5 rad of R10), the projection by 3.9e-7 mm.
static occ::handle<Geom2d_Curve> ChFi3d_OnFaceOf(const occ::handle<Geom_Curve>& theCurve,
                                                 const TopoDS_Face&             theFace,
                                                 const double                   theTol3d)
{
  const occ::handle<Geom_Surface> aSurface = BRep_Tool::Surface(theFace);
  double                          aTol     = theTol3d;
  occ::handle<Geom2d_Curve>       anOn = GeomProjLib::Curve2d(theCurve, 0.0, 1.0, aSurface, aTol);
  if (anOn.IsNull())
  {
    return anOn;
  }
  double aU1 = 0.0, aU2 = 0.0, aV1 = 0.0, aV2 = 0.0;
  BRepTools::UVBounds(theFace, aU1, aU2, aV1, aV2);
  const gp_Pnt2d aMid = anOn->Value(0.5);
  gp_Vec2d       aShift(0.0, 0.0);
  if (aSurface->IsUPeriodic())
  {
    aShift.SetX(ElCLib::InPeriod(aMid.X(), aU1, aU1 + aSurface->UPeriod()) - aMid.X());
  }
  if (aSurface->IsVPeriodic())
  {
    aShift.SetY(ElCLib::InPeriod(aMid.Y(), aV1, aV1 + aSurface->VPeriod()) - aMid.Y());
  }
  if (aShift.Magnitude() > 0.0)
  {
    anOn->Translate(aShift);
  }
  return anOn;
}

//! Whether theCurve [0, 1] lies in thePlane within theTol3d, read at five stations.
static bool ChFi3d_InPlane(const occ::handle<Geom_Curve>& theCurve,
                           const gp_Pln&                  thePlane,
                           const double                   theTol3d)
{
  for (int k = 0; k <= 4; ++k)
  {
    if (thePlane.Distance(theCurve->Value(0.25 * k)) > theTol3d)
    {
      return false;
    }
  }
  return true;
}

//! theCurve of B-spline form laid on [0, 1], its poles and weights kept.
occ::handle<Geom_BSplineCurve> ChFi3d_OnUnit(const occ::handle<Geom_Curve>& theCurve,
                                             const double                   theFirst,
                                             const double                   theLast)
{
  occ::handle<Geom_BSplineCurve> aB =
    GeomConvert::CurveToBSplineCurve(new Geom_TrimmedCurve(theCurve, theFirst, theLast));
  NCollection_Array1<double> aKnots(aB->Knots());
  BSplCLib::Reparametrize(0.0, 1.0, aKnots);
  aB->SetKnots(aKnots);
  return aB;
}

//! theCurve of B-spline form laid on [0, 1], its poles and weights kept - ChFi3d_ReparamPcurv drops the weights,
//! and the curve of a circular edge on its face is rational.
occ::handle<Geom2d_BSplineCurve> ChFi3d_OnUnit2d(const occ::handle<Geom2d_Curve>& theCurve,
                                                 const double                     theFirst,
                                                 const double                     theLast)
{
  occ::handle<Geom2d_BSplineCurve> aB =
    Geom2dConvert::CurveToBSplineCurve(new Geom2d_TrimmedCurve(theCurve, theFirst, theLast));
  NCollection_Array1<double> aKnots(aB->Knots());
  BSplCLib::Reparametrize(0.0, 1.0, aKnots);
  aB->SetKnots(aKnots);
  return aB;
}

//! The straight line from theFrom to theTo on [0, 1].
occ::handle<Geom_BSplineCurve> ChFi3d_Segment(const gp_Pnt& theFrom, const gp_Pnt& theTo)
{
  NCollection_Array1<gp_Pnt> aPoles(1, 2);
  aPoles(1) = theFrom;
  aPoles(2) = theTo;
  NCollection_Array1<double> aKnots(1, 2);
  aKnots(1) = 0.0;
  aKnots(2) = 1.0;
  NCollection_Array1<int> aMults(1, 2);
  aMults.Init(2);
  return new Geom_BSplineCurve(aPoles, aKnots, aMults, 1);
}

//! The side of the cap from theAt (the end of the blend on theSideFace) to the vertex theV at
//! thePV, theToV telling the way the side runs (from theAt to the vertex, or back): along the edge
//! through the vertex the end lies on, on the face beyond it; or straight across theSideFace where
//! that face is a plane the line lies on; or along the section of theSideFace by the plane the end
//! is cut by (theCut). None (a null face) where it is none of these.
ChFi3d_CapSide ChFi3d_SideOfCap(const ChFiDS_CommonPoint& theAt,
                                const TopoDS_Face&        theSideFace,
                                const TopoDS_Vertex&      theV,
                                const ChFiDS_Map&         theEFMap,
                                const bool                theToV,
                                const double              theTol3d,
                                const ChFi3d_CapCut&      theCut)
{
  ChFi3d_CapSide aSide;
  const gp_Pnt   aPV = BRep_Tool::Pnt(theV);
  if (theAt.IsOnArc())
  {
    const TopoDS_Edge& anArc = theAt.Arc();
    TopoDS_Vertex      aV1, aV2;
    TopExp::Vertices(anArc, aV1, aV2);
    // a side along an edge is taken where the edge between the end and the vertex lies in the plane
    // the end is cut by, straight or curved, and is not a seam of the face beyond (whose two curves
    // on it would leave the side unknown)
    if ((aV1.IsSame(theV) || aV2.IsSame(theV)) && theEFMap.Contains(anArc))
    {
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(theEFMap(anArc)); anIt.More(); anIt.Next())
      {
        if (!anIt.Value().IsSame(theSideFace))
        {
          aSide.Face = TopoDS::Face(anIt.Value());
        }
      }
      if (aSide.Face.IsNull() || BRep_Tool::IsClosed(anArc, aSide.Face))
      {
        aSide.Face.Nullify();
        return aSide;
      }
      double                         aF = 0.0, aL = 0.0;
      const occ::handle<Geom_Curve>& aCurve = BRep_Tool::Curve(anArc, aF, aL);
      double                         aPF = 0.0, aPL = 0.0;
      const occ::handle<Geom2d_Curve> aPCurve = BRep_Tool::CurveOnSurface(anArc, aSide.Face, aPF, aPL);
      if (aCurve.IsNull() || aPCurve.IsNull())
      {
        aSide.Face.Nullify();
        return aSide;
      }
      const double anAt = theAt.ParameterOnArc();
      const double anOfV = BRep_Tool::Parameter(theV, anArc);
      if (std::abs(anOfV - anAt) <= Precision::PConfusion())
      {
        aSide.Face.Nullify();
        return aSide;
      }
      // the piece of the edge between the end and the vertex, laid the way the side runs; a piece
      // laid against the parameter of the edge is reversed after it is laid on [0, 1]
      const double aLo = std::min(anAt, anOfV);
      const double aHi = std::max(anAt, anOfV);
      occ::handle<Geom_BSplineCurve> aPiece = ChFi3d_OnUnit(aCurve, aLo, aHi);
      if (!ChFi3d_InPlane(aPiece, theCut.Plane, theTol3d))
      {
        aSide.Face.Nullify();
        return aSide;
      }
      ChFi3d_LaidTheWay(aPiece, (anAt < anOfV) == theToV);
      const bool isLine = BRepAdaptor_Curve(anArc).GetType() == GeomAbs_Line;
      if (isLine)
      {
        occ::handle<Geom2d_BSplineCurve> aPiece2d = ChFi3d_OnUnit2d(aPCurve, aLo, aHi);
        ChFi3d_LaidTheWay(aPiece2d, (anAt < anOfV) == theToV);
        aSide.OnFace = aPiece2d;
      }
      else
      {
        aSide.OnFace = ChFi3d_OnFaceOf(aPiece, aSide.Face, theTol3d);
        if (aSide.OnFace.IsNull())
        {
          aSide.Face.Nullify();
          return aSide;
        }
      }
      aSide.Curve      = aPiece;
      aSide.Along      = anArc;
      aSide.IsStraight = isLine;
      return aSide;
    }
  }
  // straight across a plane: the line from the end to the vertex lies on it
  const occ::handle<Geom_Surface> aSurface = BRep_Tool::Surface(theSideFace);
  const occ::handle<Geom_Plane>   aPlane   = occ::down_cast<Geom_Plane>(aSurface);
  if (aPlane.IsNull())
  {
    // ALONG THE SECTION OF ANY OTHER FACE by the plane the end is cut by: the piece of that section
    // between the end and the vertex, its middle on the face (a closed section of a cylinder has
    // two ways round)
    GeomAPI_IntSS aSection(aSurface, new Geom_Plane(theCut.Plane), theTol3d);
    if (!aSection.IsDone())
    {
      return aSide;
    }
    for (int i = 1; i <= aSection.NbLines(); ++i)
    {
      const occ::handle<Geom_Curve>& aLine = aSection.Line(i);
      double                         anAt = 0.0, anOfV = 0.0;
      if (!GeomLib_Tool::Parameter(aLine, theAt.Point(), theTol3d, anAt)
          || !GeomLib_Tool::Parameter(aLine, aPV, theTol3d, anOfV)
          || std::abs(anAt - anOfV) <= Precision::PConfusion())
      {
        continue;
      }
      double aLo = std::min(anAt, anOfV);
      double aHi = std::max(anAt, anOfV);
      // the way round whose middle stands on the face
      if (aLine->IsPeriodic())
      {
        const gp_Pnt               aMid = aLine->Value(0.5 * (aLo + aHi));
        GeomAPI_ProjectPointOnSurf anOnto(aMid, aSurface);
        if (anOnto.NbPoints() == 0)
        {
          continue;
        }
        double aU = 0.0, aV = 0.0;
        anOnto.LowerDistanceParameters(aU, aV);
        BRepClass_FaceClassifier aClass(theSideFace, gp_Pnt2d(aU, aV), theTol3d);
        if (aClass.State() == TopAbs_OUT)
        {
          const double aPeriod = aLine->Period();
          const double aWas    = aLo;
          aLo                  = aHi;
          aHi                  = aWas + aPeriod;
        }
      }
      occ::handle<Geom_BSplineCurve> aPiece = ChFi3d_OnUnit(aLine, aLo, aHi);
      // the piece runs from aLo: from the end where aLo is the end's
      const bool fromAt = std::abs(aLo - anAt) <= Precision::PConfusion()
                          || (aLine->IsPeriodic()
                              && std::abs(aLo - anAt - aLine->Period()) <= Precision::PConfusion());
      ChFi3d_LaidTheWay(aPiece, fromAt == theToV);
      aSide.OnFace = ChFi3d_OnFaceOf(aPiece, theSideFace, theTol3d);
      if (aSide.OnFace.IsNull())
      {
        return aSide;
      }
      aSide.Face       = theSideFace;
      aSide.Curve      = aPiece;
      aSide.IsStraight = !occ::down_cast<Geom_Line>(aLine).IsNull();
      return aSide;
    }
    return aSide;
  }
  if (aPlane->Pln().Distance(aPV) > theTol3d || aPlane->Pln().Distance(theAt.Point()) > theTol3d)
  {
    return aSide;
  }
  const gp_Pnt aFrom = theToV ? theAt.Point() : aPV;
  const gp_Pnt aTo   = theToV ? aPV : theAt.Point();
  double       aU1 = 0.0, aV1 = 0.0, aU2 = 0.0, aV2 = 0.0;
  ElSLib::Parameters(aPlane->Pln(), aFrom, aU1, aV1);
  ElSLib::Parameters(aPlane->Pln(), aTo, aU2, aV2);
  aSide.Face   = theSideFace;
  aSide.Curve  = ChFi3d_Segment(aFrom, aTo);
  ChFi3d_ComputePCurv(gp_Pnt2d(aU1, aV1), gp_Pnt2d(aU2, aV2), aSide.OnFace, 0.0, 1.0);
  return aSide;
}

//! The transition of theFace across theCurve (on it theOnFace) at its parameter theAt: FORWARD
//! where the part of the face that stays - away from theRemoved, the side of the material the blend
//! takes off - lies on the left of the curve about the face's own normal.
TopAbs_Orientation ChFi3d_KeptTransition(const TopoDS_Face&               theFace,
                                         const occ::handle<Geom_Curve>&   theCurve,
                                         const occ::handle<Geom2d_Curve>& theOnFace,
                                         const double                     theAt,
                                         const gp_Vec&                    theRemoved)
{
  gp_Pnt aP;
  gp_Vec aT;
  theCurve->D1(theAt, aP, aT);
  const gp_Pnt2d aUV = theOnFace->Value(theAt);
  gp_Pnt         aOn;
  gp_Vec         aDU, aDV;
  BRep_Tool::Surface(theFace)->D1(aUV.X(), aUV.Y(), aOn, aDU, aDV);
  const gp_Vec aLeft = aDU.Crossed(aDV).Crossed(aT);
  return aLeft.Dot(theRemoved.Reversed()) > 0.0 ? TopAbs_FORWARD : TopAbs_REVERSED;
}

} // namespace

//=================================================================================================

//! One end of theStripe capped, as ChFi3d_PerformStoppedEnd says; isFirst tells which.
static void ChFi3d_CapEnd(const occ::handle<ChFiDS_Stripe>& theStripe,
                          TopOpeBRepDS_DataStructure&       theDS,
                          const ChFiDS_Map&                 theEFMap,
                          const ChFiDS_StripeMap&           theVDataMap,
                          NCollection_DataMap<TopoDS_Shape, NCollection_List<int>, TopTools_ShapeMapHasher>&
                                       theEVIMap,
                          const double theTolesp,
                          const double theTol3d,
                          const double theTol2d,
                          NCollection_Map<int>& theCaps,
                          const bool   isFirst)
{
  const occ::handle<ChFiDS_Spine>&                    aSpine = theStripe->Spine();
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& aSeq   = theStripe->ChangeSetOfSurfData()->ChangeSequence();
  if (!aSpine->IsStoppedExtremity(isFirst) || aSeq.IsEmpty())
  {
    return;
  }
  const TopoDS_Vertex aV = isFirst ? aSpine->FirstVertex() : aSpine->LastVertex();
  // a vertex other stripes end at too is a corner of several (PerformMoreThreeCorner)
  int aStripesAtV = 0;
  for (int anIndex = 1; anIndex <= theVDataMap.Extent(); ++anIndex)
  {
    if (theVDataMap.FindKey(anIndex).IsSame(aV))
    {
      aStripesAtV = theVDataMap.FindFromIndex(anIndex).Extent();
    }
  }
  if (theEVIMap.IsBound(aV) || aStripesAtV != 1)
  {
    return;
  }
  const double aEnd = isFirst ? aSpine->FirstParameter(1) : aSpine->LastParameter(aSpine->NbEdges());
  const occ::handle<ChFiDS_SurfData> aSD = isFirst ? aSeq.First() : aSeq.Last();
  const double anEndOfSD = isFirst ? aSD->FirstSpineParam() : aSD->LastSpineParam();
  if (std::abs(anEndOfSD - aEnd) > theTolesp)
  {
    return;
  }
  const ChFiDS_CommonPoint& aCV1 = aSD->Vertex(isFirst, 1);
  const ChFiDS_CommonPoint& aCV2 = aSD->Vertex(isFirst, 2);
  if (aCV1.Point().Distance(aCV2.Point()) <= theTol3d)
  {
    return;
  }
  gp_Pnt anOnSpine;
  gp_Vec aTangent;
  aSpine->D1(aEnd, anOnSpine, aTangent);
  if (aTangent.Magnitude() <= gp::Resolution())
  {
    return;
  }
  aTangent.Normalize();
  const gp_Pnt aPV = BRep_Tool::Pnt(aV);
  if (std::abs(gp_Vec(aPV, aCV1.Point()).Dot(aTangent)) > theTol3d
      || std::abs(gp_Vec(aPV, aCV2.Point()).Dot(aTangent)) > theTol3d)
  {
    return;
  }
  // the material the blend takes off lies back along the spine from its last end, on from its
  // first, and the sides keep to it; the blend of a concave edge adds material there instead, so its
  // cap faces the other way (a rounding R1 over the middle of the inner edge of a step capped as a
  // convex one had both caps BadOrientationOfSubshape, their areas -0.214602; turning the sides with
  // it left 2500.109 for 2502.146); the sides run in the order of the stripe: from the section to the
  // vertex at the last end, from the vertex to the section at the first
  const TopoDS_Edge& anEndEdge = aSpine->Edges(isFirst ? 1 : aSpine->NbEdges());
  const bool         aConcave =
    aSD->Index(1) > 0 && aSD->Index(2) > 0
    && ChFi3d::DefineConnectType(anEndEdge,
                                 TopoDS::Face(theDS.Shape(aSD->Index(1))),
                                 TopoDS::Face(theDS.Shape(aSD->Index(2))),
                                 Precision::Angular(),
                                 false)
         == ChFiDS_Concave;
  const gp_Vec aRemoved = isFirst ? aTangent : aTangent.Reversed();
  const gp_Vec aFaced   = aConcave ? aRemoved.Reversed() : aRemoved;
  const bool   aToV     = !isFirst;
  ChFi3d_CapSide aSides[2];
  bool           aSidesFound = true;
  for (int aOnS = 1; aOnS <= 2; ++aOnS)
  {
    if (aSD->Index(aOnS) <= 0)
    {
      return;
    }
    const TopoDS_Face aFace = TopoDS::Face(theDS.Shape(aSD->Index(aOnS)));
    aSides[aOnS - 1]        = ChFi3d_SideOfCap(aSD->Vertex(isFirst, aOnS),
                                               aFace,
                                               aV,
                                               theEFMap,
                                               aToV,
                                               theTol3d,
                                               ChFi3d_CapCut{gp_Pln(aPV, gp_Dir(aTangent))});
    aSidesFound      = aSidesFound && !aSides[aOnS - 1].Face.IsNull();
  }
  if (!aSidesFound)
  {
    return;
  }
  // the section at the end, on the surface of the blend, from its point on S1 to its point on S2
  const ChFiDS_FaceInterference& aFI1 = aSD->Interference(1);
  const ChFiDS_FaceInterference& aFI2 = aSD->Interference(2);
  if (aFI1.PCurveOnSurf().IsNull() || aFI2.PCurveOnSurf().IsNull())
  {
    return;
  }
  occ::handle<Geom_Curve>   aSection;
  occ::handle<Geom2d_Curve> aSectionOnBlend;
  double                    aFrom = 0.0, aTo = 0.0, aReached = 0.0;
  ChFi3d_ComputeArete(aCV1,
                      aFI1.PCurveOnSurf()->Value(aFI1.Parameter(isFirst)),
                      aCV2,
                      aFI2.PCurveOnSurf()->Value(aFI2.Parameter(isFirst)),
                      theDS.Surface(aSD->Surf()).Surface(),
                      aSection,
                      aSectionOnBlend,
                      aFrom,
                      aTo,
                      theTol3d,
                      theTol2d,
                      aReached,
                      0);
  // the whole section in the plane across the spine, not its two ends only
  if (aSection.IsNull()
      || std::abs(gp_Vec(aPV, aSection->Value(0.5 * (aFrom + aTo))).Dot(aTangent)) > theTol3d)
  {
    return;
  }
  // the cap: the section ruled to the vertex, of degree 1 across (u) and of the section along (v):
  // u = 0 at the end of the stripe it joins at the last end, at the vertex at the first
  const occ::handle<Geom_BSplineCurve> aRow = GeomConvert::CurveToBSplineCurve(
    new Geom_TrimmedCurve(aSection, aFrom, aTo));
  const int                  aNb = aRow->NbPoles();
  NCollection_Array2<gp_Pnt> aPoles(1, 2, 1, aNb);
  NCollection_Array2<double> aWeights(1, 2, 1, aNb);
  for (int j = 1; j <= aNb; ++j)
  {
    aPoles(isFirst ? 2 : 1, j)   = aRow->Pole(j);
    aPoles(isFirst ? 1 : 2, j)   = aPV;
    aWeights(1, j)               = aRow->Weight(j);
    aWeights(2, j)               = aRow->Weight(j);
  }
  NCollection_Array1<double> anUKnots(1, 2);
  anUKnots(1) = 0.0;
  anUKnots(2) = 1.0;
  NCollection_Array1<int> anUMults(1, 2);
  anUMults.Init(2);
  occ::handle<Geom_BSplineSurface> aCap = new Geom_BSplineSurface(aPoles,
                                                                  aWeights,
                                                                  anUKnots,
                                                                  aRow->Knots(),
                                                                  anUMults,
                                                                  aRow->Multiplicities(),
                                                                  1,
                                                                  aRow->Degree());
  const double aV1 = aRow->FirstParameter();
  const double aV2 = aRow->LastParameter();
  // A SIDE ALONG A CURVE: the cap filled between the two sides from the vertex and the section, in
  // the layout of the ruled one (u 0 the vertex at the first end, the section at u 1 in its own
  // parameter, the side on S1 at v first); a ruled cap runs straight off the curved face and takes
  // 0.239773 mm^3 too much of a rounding R1 there
  if (!aSides[0].IsStraight || !aSides[1].IsStraight)
  {
    const auto aFromV = [aToV](const occ::handle<Geom_Curve>& theSide) {
      occ::handle<Geom_BSplineCurve> aCopy = occ::down_cast<Geom_BSplineCurve>(theSide->Copy());
      if (!aCopy.IsNull())
      {
        ChFi3d_LaidTheWay(aCopy, !aToV);
      }
      return aCopy;
    };
    const occ::handle<Geom_BSplineCurve> aS1 = aFromV(aSides[0].Curve);
    const occ::handle<Geom_BSplineCurve> aS2 = aFromV(aSides[1].Curve);
    if (aS1.IsNull() || aS2.IsNull())
    {
      return;
    }
    GeomFill_BSplineCurves           aFill(aS1, aRow, aS2, GeomFill_StretchStyle);
    occ::handle<Geom_BSplineSurface> aFilled = aFill.Surface();
    if (aFilled.IsNull())
    {
      return;
    }
    if (!isFirst)
    {
      aFilled->UReverse();
    }
    const double aUAtV  = isFirst ? 0.0 : 1.0;
    const double aUAtCV = isFirst ? 1.0 : 0.0;
    if (aFilled->Value(aUAtV, aV1).Distance(aPV) > theTol3d
        || aFilled->Value(aUAtCV, aV1).Distance(aCV1.Point()) > theTol3d)
    {
      return;
    }
    aCap = aFilled;
  }

  occ::handle<ChFiDS_SurfData> aCapSD = new ChFiDS_SurfData();
  aCapSD->ChangeSurf(theDS.AddSurface(TopOpeBRepDS_Surface(aCap, std::max(aReached, theTol3d))));
  aCapSD->ChangeIndexOfS1(theDS.AddShape(aSides[0].Face));
  aCapSD->ChangeIndexOfS2(theDS.AddShape(aSides[1].Face));
  if (!aSides[0].Along.IsNull())
  {
    aCapSD->SetIndexOfC1(theDS.AddShape(aSides[0].Along));
  }
  if (!aSides[1].Along.IsNull())
  {
    aCapSD->SetIndexOfC2(theDS.AddShape(aSides[1].Along));
  }
  // the sides on the cap: the lines v = v1 (S1) and v = v2 (S2), u running 0 -> 1 as the stripe
  const double aVOf[2] = {aV1, aV2};
  for (int aOnS = 1; aOnS <= 2; ++aOnS)
  {
    const ChFi3d_CapSide&            aSide = aSides[aOnS - 1];
    occ::handle<Geom2d_Curve> anOnCap;
    ChFi3d_ComputePCurv(gp_Pnt2d(0.0, aVOf[aOnS - 1]), gp_Pnt2d(1.0, aVOf[aOnS - 1]), anOnCap, 0.0, 1.0);
    const int anIndex = theDS.AddCurve(TopOpeBRepDS_Curve(aSide.Curve, theTol3d));
    ChFiDS_FaceInterference& anFI = aCapSD->ChangeInterference(aOnS);
    anFI.SetInterference(anIndex,
                         ChFi3d_KeptTransition(aSide.Face, aSide.Curve, aSide.OnFace, 0.5, aRemoved),
                         aSide.OnFace,
                         anOnCap);
    anFI.SetFirstParameter(0.0);
    anFI.SetLastParameter(1.0);
    // the end the cap joins the stripe at: the end of the blend as it is; the other: the vertex
    aCapSD->ChangeVertex(!isFirst, aOnS) = aSD->Vertex(isFirst, aOnS);
    ChFiDS_CommonPoint& anAtV = aCapSD->ChangeVertex(isFirst, aOnS);
    anAtV.Reset();
    anAtV.SetVertex(aV);
    anAtV.SetPoint(aPV);
    anAtV.SetParameter(aEnd);
    anAtV.SetTolerance(std::max(theTol3d, BRep_Tool::Tolerance(aV)));
  }
  aCapSD->FirstSpineParam(aEnd);
  aCapSD->LastSpineParam(aEnd);
  // the cap faces the material taken off, or the material added past a concave edge: its own normal
  // there FORWARD
  gp_Pnt aMid;
  gp_Vec aDU, aDV;
  aCap->D1(0.5, 0.5 * (aV1 + aV2), aMid, aDU, aDV);
  aCapSD->ChangeOrientation() =
    aDU.Crossed(aDV).Dot(aFaced) > 0.0 ? TopAbs_FORWARD : TopAbs_REVERSED;
  if (isFirst)
  {
    aSeq.Prepend(aCapSD);
  }
  else
  {
    aSeq.Append(aCapSD);
  }
  NCollection_List<int> aSurfaces;
  aSurfaces.Append(aCapSD->Surf());
  theEVIMap.Bind(aV, aSurfaces);
  theCaps.Add(aCapSD->Surf());
}

//=================================================================================================

//! THE CAP ACROSS A STOPPED END: a blend stopped at a vertex inside its tangent chain is cut square
//! there, by a flat face across the spine - the section of the blend at the vertex ruled to the
//! vertex itself - laid as one more surface of the stripe, so that the end becomes a point at the
//! vertex the corner closes (PerformSingularCorner). The end is taken only where the section of the
//! last surface lies in the plane through the vertex square to the spine, both its sides reach the
//! vertex along an edge through it or straight across a plane, and nothing else meets the vertex;
//! any other end is left to the corner, which runs the blend out in a patch along the next edge of
//! the chain (measured: a rounding R1 of a line going on into an arc takes 0.0879 mm^3 past the cut
//! there, a bevel of 1 0.1872).
static void ChFi3d_PerformStoppedEnd(const occ::handle<ChFiDS_Stripe>& theStripe,
                                     TopOpeBRepDS_DataStructure&       theDS,
                                     const ChFiDS_Map&                 theEFMap,
                                     const ChFiDS_StripeMap&           theVDataMap,
                                     NCollection_DataMap<TopoDS_Shape, NCollection_List<int>, TopTools_ShapeMapHasher>&
                                                 theEVIMap,
                                     const double theTolesp,
                                     const double theTol3d,
                                     const double theTol2d,
                                     NCollection_Map<int>& theCaps)
{
  const occ::handle<ChFiDS_Spine>& aSpine = theStripe->Spine();
  if (aSpine.IsNull() || aSpine->IsPeriodic())
  {
    return;
  }
  for (const bool isFirst : {true, false})
  {
    // an end whose cap cannot be laid is left to the corner: a fault in laying it does not fail the stripe
    try
    {
      OCC_CATCH_SIGNALS
      ChFi3d_CapEnd(theStripe, theDS, theEFMap, theVDataMap, theEVIMap, theTolesp, theTol3d, theTol2d, theCaps, isFirst);
    }
    catch (Standard_Failure const&)
    {
    }
  }
}

//=================================================================================================

namespace
{

//! Where the crossing of a section with a face run into is taken.
enum class ChFi3d_Crossing
{
  //! Inside the face or on its bounds.
  Inside,
  //! Anywhere on its surface: the face is buried in the body there (a wall a blend that ran off
  //! past it meets beyond its bounds), and the blend takes off the material and lays it bare.
  OnItsSurface
};

//! How far the end of a section may stand off the surface of a face beyond and still cross it at
//! that end, in 3D tolerances of the stripe: taken at ten, the end of a side laid on the face
//! standing off it by its approximation's sag.
constexpr double THE_END_ON_FACE = 10.0;

//! Where the section of theSD at its first (theIsFirst) or last end crosses theBeyond, as theWhere
//! takes it: the point, its parameters on the surface of the blend and on theBeyond. False where it
//! does not cross the face so.
bool ChFi3d_SectionMeets(const occ::handle<ChFiDS_SurfData>& theSD,
                         const bool                          theIsFirst,
                         const occ::handle<Geom_Surface>&    theBlend,
                         const TopoDS_Face&                  theBeyond,
                         const double                        theTol3d,
                         const double                        theTol2d,
                         const ChFi3d_Crossing               theWhere,
                         NCollection_Array1<double>&         theParams,
                         gp_Pnt&                             thePoint)
{
  const ChFiDS_FaceInterference& aFI1 = theSD->Interference(1);
  const ChFiDS_FaceInterference& aFI2 = theSD->Interference(2);
  if (aFI1.PCurveOnSurf().IsNull() || aFI2.PCurveOnSurf().IsNull())
  {
    return false;
  }
  occ::handle<Geom_Curve>   aSection;
  occ::handle<Geom2d_Curve> anOnBlend;
  double                    aFrom = 0.0, aTo = 0.0, aReached = 0.0;
  ChFi3d_ComputeArete(theSD->Vertex(theIsFirst, 1),
                      aFI1.PCurveOnSurf()->Value(aFI1.Parameter(theIsFirst)),
                      theSD->Vertex(theIsFirst, 2),
                      aFI2.PCurveOnSurf()->Value(aFI2.Parameter(theIsFirst)),
                      theBlend,
                      aSection,
                      anOnBlend,
                      aFrom,
                      aTo,
                      theTol3d,
                      theTol2d,
                      aReached,
                      0);
  if (aSection.IsNull() || anOnBlend.IsNull())
  {
    return false;
  }
  GeomAPI_IntCS aMeet(new Geom_TrimmedCurve(aSection, aFrom, aTo), BRep_Tool::Surface(theBeyond));
  if (!aMeet.IsDone())
  {
    return false;
  }
  int aFound = 0;
  for (int i = 1; i <= aMeet.NbPoints() && aFound == 0; ++i)
  {
    const TopAbs_State aState = BRepClass_FaceClassifier(theBeyond, aMeet.Point(i), theTol3d).State();
    if (aState == TopAbs_IN || aState == TopAbs_ON)
    {
      aFound = i;
    }
  }
  if (aFound == 0 && theWhere == ChFi3d_Crossing::OnItsSurface && aMeet.NbPoints() > 0)
  {
    aFound = 1;
  }
  // a section ending on the surface (an end cut where two faces beyond meet,
  // ChFi3d_CutAtMeetOfBeyond) crosses it at its end, where the intersection of a curve and a
  // surface may hold no point; the end of a side laid already stands off the surface by the sag of
  // its approximation, up to the 3D tolerance (1.00045e-4 against 1e-4 at an end of the plate R3
  // between feet R1)
  if (aFound == 0)
  {
    // either end of the section: which of them stands on the face beyond is not told by the side
    // laid (feet R0.5 and R2 under the plate edge R3 take one and the other)
    for (const double anAt : {aFrom, aTo})
    {
      const gp_Pnt               anEnd = aSection->Value(anAt);
      GeomAPI_ProjectPointOnSurf anOn(anEnd, BRep_Tool::Surface(theBeyond));
      if (anOn.NbPoints() == 0 || anOn.LowerDistance() > THE_END_ON_FACE * theTol3d)
      {
        continue;
      }
      const TopAbs_State aState = BRepClass_FaceClassifier(theBeyond, anEnd, theTol3d).State();
      if (theWhere == ChFi3d_Crossing::OnItsSurface || aState == TopAbs_IN || aState == TopAbs_ON)
      {
        double aU = 0.0, aV = 0.0;
        anOn.LowerDistanceParameters(aU, aV);
        const gp_Pnt2d anOnB = anOnBlend->Value(anAt);
        thePoint             = anEnd;
        theParams(1)         = anOnB.X();
        theParams(2)         = anOnB.Y();
        theParams(3)         = aU;
        theParams(4)         = aV;
        return true;
      }
    }
    return false;
  }
  double aU = 0.0, aV = 0.0, aW = 0.0;
  aMeet.Parameters(aFound, aU, aV, aW);
  const gp_Pnt2d anOn = anOnBlend->Value(aW);
  thePoint            = aMeet.Point(aFound);
  theParams(1)        = anOn.X();
  theParams(2)        = anOn.Y();
  theParams(3)        = aU;
  theParams(4)        = aV;
  return true;
}

} // namespace

//=================================================================================================

//! Where the contact of a side of a surface data kept on the surface of its face stands against
//! that face: off it all along (cut by the face it runs into), back on it all along, off it then
//! back on it once (cut where it comes back), on it then off it once (cut where it leaves), or on
//! and off it more often than that.
enum class ChFi3d_Contact
{
  Off,
  Back,
  Returns,
  LeavesOnce,
  Leaves
};

//! The face run off past an edge whose extended face the side theOnS of theSD touches; null where the
//! side touches a face of the shape.
static const ChFi3d_Overflowed* ChFi3d_OverflowOf(const occ::handle<ChFiDS_SurfData>&       theSD,
                                                  const int                                 theOnS,
                                                  const TopOpeBRepDS_DataStructure&         theDS,
                                                  const NCollection_List<ChFi3d_Overflowed>& theOverflowed)
{
  const TopoDS_Shape& aFace = theDS.Shape(theSD->Index(theOnS));
  for (NCollection_List<ChFi3d_Overflowed>::Iterator anIt(theOverflowed); anIt.More(); anIt.Next())
  {
    if (anIt.Value().Extended.IsSame(aFace))
    {
      return &anIt.Value();
    }
  }
  return nullptr;
}

//! Whether the contact of theSD on its side theOnS at its walk parameter theT lies on theFace (inside
//! or on its bounds): the curve of the contact on the extended face is on the surface of theFace.
static bool ChFi3d_ContactInside(const occ::handle<ChFiDS_SurfData>& theSD,
                                 const int                           theOnS,
                                 const TopoDS_Face&                  theFace,
                                 const double                        theT,
                                 const double                        theTol2d)
{
  const gp_Pnt2d anUV =
    ChFi3d_InPeriodOf(theFace, theSD->Interference(theOnS).PCurveOnFace()->Value(theT));
  const TopAbs_State aState = BRepClass_FaceClassifier(theFace, anUV, theTol2d).State();
  return aState == TopAbs_IN || aState == TopAbs_ON;
}

//! The stations along the contact of a side its standing against the face is read at, ends excluded.
static constexpr int THE_CONTACT_STATIONS = 16;

//! Where the contact of theSD on theOnS stands against the face it ran off: read at stations inside
//! it. On all along is back; for a side that ran off past a wall ([`ChFi3d_Overflowed::RunOff`]) an
//! end standing on the edge it ran off at still counts as back, and on then off once is a leaving;
//! for a side run into an obstacle that end counts as off the face, as it is by its making. Off
//! then on once is a return; anything changing more is refused.
static ChFi3d_Contact ChFi3d_ContactOn(const occ::handle<ChFiDS_SurfData>& theSD,
                                       const int                           theOnS,
                                       const ChFi3d_Overflowed&            theOver,
                                       const double                        theTol2d)
{
  const ChFiDS_FaceInterference& anFI = theSD->Interference(theOnS);
  if (anFI.PCurveOnFace().IsNull())
  {
    return ChFi3d_Contact::Off;
  }
  const double aFirst = anFI.FirstParameter();
  const double aLast  = anFI.LastParameter();
  int          aChanges = 0;
  int          aBackAt  = 0;
  bool         aPrevIn  = false;
  bool         anAnyIn  = false;
  bool         anAllIn  = true;
  for (int k = 1; k <= THE_CONTACT_STATIONS; ++k)
  {
    const double aT  = aFirst + (aLast - aFirst) * (k - 0.5) / THE_CONTACT_STATIONS;
    const bool   anIn = ChFi3d_ContactInside(theSD, theOnS, theOver.Face, aT, theTol2d);
    if (k > 1 && anIn != aPrevIn)
    {
      ++aChanges;
      aBackAt = anIn ? k : aBackAt;
    }
    aPrevIn = anIn;
    anAnyIn = anAnyIn || anIn;
    anAllIn = anAllIn && anIn;
  }
  const ChFiDS_CommonPoint& aStart          = theSD->Vertex(true, theOnS);
  const bool                aStartsAtRunOff = aStart.IsOnArc() && aStart.Arc().IsSame(theOver.Edge);
  const bool                aRanOffAWall    = theOver.RunOff.IsOnArc();
  if (anAllIn && (!aStartsAtRunOff || aRanOffAWall))
  {
    return ChFi3d_Contact::Back;
  }
  if (!anAnyIn)
  {
    return ChFi3d_Contact::Off;
  }
  // on at the first station then off from one station to the end: one leaving
  if (aRanOffAWall && aChanges == 1 && !aPrevIn)
  {
    return ChFi3d_Contact::LeavesOnce;
  }
  // off at the first station then on from one station to the end: one return
  return aChanges == 1 && aBackAt > 1 && aPrevIn ? ChFi3d_Contact::Returns : ChFi3d_Contact::Leaves;
}

//! The side theOnS of theSD laid on the face of index theFace.
static void ChFi3d_SideOn(const occ::handle<ChFiDS_SurfData>& theSD, const int theOnS, const int theFace)
{
  if (theOnS == 1)
  {
    theSD->ChangeIndexOfS1(theFace);
  }
  else
  {
    theSD->ChangeIndexOfS2(theFace);
  }
}

//! Which way the contact of a cut side crosses the edge of the face it ran off.
enum class ChFi3d_ReturnWay
{
  //! Off the face, then back onto it.
  Back,
  //! On the face, then off it.
  Away
};

//! The side of a surface data whose contact comes back onto the face it ran off, or leaves it, that
//! face, the tolerance the cut is laid at, and which way the contact crosses.
struct ChFi3d_Return
{
  int                      OnS;
  const ChFi3d_Overflowed* Over;
  double                   Tol3d;
  ChFi3d_ReturnWay         Way = ChFi3d_ReturnWay::Back;
};

//! The sign of the turn from the curve of theArc on theFace to the contact curve of theSide at
//! theT, both in the parameters of the face: which way across the edge the contact goes.
static double ChFi3d_TurnAcross(const TopoDS_Edge&             theArc,
                                const TopoDS_Face&             theFace,
                                const double                   theOnArc,
                                const ChFiDS_FaceInterference& theSide,
                                const double                   theT)
{
  double                          aF = 0.0, aL = 0.0;
  const occ::handle<Geom2d_Curve> anArc2d = BRep_Tool::CurveOnSurface(theArc, theFace, aF, aL);
  if (anArc2d.IsNull())
  {
    return 0.0;
  }
  gp_Pnt2d aP;
  gp_Vec2d anAlongArc, anAlongContact;
  anArc2d->D1(theOnArc, aP, anAlongArc);
  theSide.PCurveOnFace()->D1(theT, aP, anAlongContact);
  return anAlongArc.Crossed(anAlongContact);
}

//! -1 for a reversed shape, 1 for any other.
static double ChFi3d_SignOf(const TopoDS_Shape& theShape)
{
  return theShape.Orientation() == TopAbs_REVERSED ? -1.0 : 1.0;
}

//! An edge of a face and the parameter of a point on it.
struct ChFi3d_OnEdge
{
  TopoDS_Edge Edge;
  double      Parameter = 0.0;
};

//! The edge of theFace nearest thePoint within theTol, as the face holds it (oriented), with the
//! parameter of the point on it; a null edge where none is so near.
static ChFi3d_OnEdge ChFi3d_EdgeHolding(const TopoDS_Face& theFace, const gp_Pnt& thePoint, const double theTol)
{
  ChFi3d_OnEdge aFound;
  double        aNearest = theTol;
  for (TopExp_Explorer anEdges(theFace, TopAbs_EDGE); anEdges.More(); anEdges.Next())
  {
    const TopoDS_Edge&            anEdge = TopoDS::Edge(anEdges.Current());
    double                        aF = 0.0, aL = 0.0;
    const occ::handle<Geom_Curve> aCurve = BRep_Tool::Curve(anEdge, aF, aL);
    if (aCurve.IsNull())
    {
      continue;
    }
    GeomAPI_ProjectPointOnCurve aProject(thePoint, aCurve, aF, aL);
    if (aProject.NbPoints() > 0 && aProject.LowerDistance() <= aNearest)
    {
      aNearest            = aProject.LowerDistance();
      aFound.Edge         = anEdge;
      aFound.Parameter    = aProject.LowerDistanceParameter();
    }
  }
  return aFound;
}

//! How far the far end of the piece of a cut surface data off its face may stand from the cut and
//! still be the point the side ran off at, in 3D tolerances of the stripe: taken at ten, which
//! holds the one end the plate rounded R2 between feet R0.5 brings to it and keeps out a point of
//! an edge of the face, every one of which stands a whole side off.
static constexpr double THE_CUT_REACH = 10.0;

//! THE SURFACE DATA AT theIndex OF theSeq CUT WHERE THE CONTACT OF ITS SIDE COMES BACK ONTO THE
//! FACE IT RAN OFF, OR LEAVES IT (theReturn): the walk parameter of the crossing found by halving
//! between where it is off and where it is on; the piece before kept at theIndex, the piece after
//! put after it - its own copy of the surface, of the curves and of their curves on the faces, its
//! interferences from the cut on. At the cut the side stands on the edge of the face nearest the
//! point of return, its transition on it read against the one the contact left the face by - the
//! same where it crosses its edge the same way, the other where the other way (a leaving read
//! against the end it leaves from, or the point a side that ran off past a wall left at); the other
//! side at its point on the blend. For a side that ran off past a wall the piece on the face is
//! laid on it at once, and the far end of the piece off it, standing at the cut, holds its contact
//! walked on. False where no edge of the face holds the point of return or a curve is missing.
static bool ChFi3d_CutAtReturn(NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& theSeq,
                               const int                                          theIndex,
                               const ChFi3d_Return&                               theReturn,
                               TopOpeBRepDS_DataStructure&                        theDS)
{
  const int                          theOnS = theReturn.OnS;
  const ChFi3d_Overflowed&           theOver = *theReturn.Over;
  const double                       theTol3d = theReturn.Tol3d;
  const occ::handle<ChFiDS_SurfData> aSD  = theSeq.Value(theIndex);
  const ChFiDS_FaceInterference&     anFI = aSD->Interference(theOnS);
  const ChFiDS_FaceInterference&     anOtherFI = aSD->Interference(3 - theOnS);
  if (anFI.PCurveOnFace().IsNull() || anOtherFI.PCurveOnSurf().IsNull() || anOtherFI.PCurveOnFace().IsNull())
  {
    return false;
  }
  const occ::handle<Geom_Surface> aBlend = theDS.Surface(aSD->Surf()).Surface();
  double                          aLo    = anFI.FirstParameter();
  double                          aHi    = anFI.LastParameter();
  for (int k = 0; k < 40 && aHi - aLo > Precision::PConfusion(); ++k)
  {
    const double aMid = 0.5 * (aLo + aHi);
    const bool   anInside =
      ChFi3d_ContactInside(aSD, theOnS, theOver.Face, aMid, Precision::PConfusion());
    (anInside != (theReturn.Way == ChFi3d_ReturnWay::Away) ? aHi : aLo) = aMid;
  }
  const double aW = 0.5 * (aLo + aHi);
  // the point of return on the face, and the edge of the face holding it
  const gp_Pnt2d                  anUV     = anFI.PCurveOnFace()->Value(aW);
  const occ::handle<Geom_Surface> aSurface = BRep_Tool::Surface(theOver.Face);
  const gp_Pnt                    aBack    = aSurface->Value(anUV.X(), anUV.Y());
  // the edges as the walker sees them, on the face forward: a transition on an arc is read against
  // the edge oriented in that face
  const ChFi3d_OnEdge aHolding =
    ChFi3d_EdgeHolding(TopoDS::Face(theOver.Face.Oriented(TopAbs_FORWARD)), aBack, theTol3d);
  const TopoDS_Edge&              anArc    = aHolding.Edge;
  const double                    anOnArc  = aHolding.Parameter;
  if (anArc.IsNull())
  {
    return false;
  }
  // the transition of the return: as the leaving's where the contact crosses its edge the same way
  // as it left by, the other where the other way
  const bool         isAway = theReturn.Way == ChFi3d_ReturnWay::Away;
  ChFiDS_CommonPoint aLeft  = aSD->Vertex(!isAway, theOnS);
  if (!aLeft.IsOnArc() && theOver.RunOff.IsOnArc())
  {
    aLeft = theOver.RunOff;
  }
  TopAbs_Orientation aBy = TopAbs_FORWARD;
  if (aLeft.IsOnArc())
  {
    const double aLeftTurn =
      ChFi3d_TurnAcross(aLeft.Arc(),
                        theOver.Face,
                        aLeft.ParameterOnArc(),
                        anFI,
                        isAway ? anFI.LastParameter() : anFI.FirstParameter())
      * ChFi3d_SignOf(aLeft.Arc());
    const double aBackTurn = ChFi3d_TurnAcross(anArc, theOver.Face, anOnArc, anFI, aW) * ChFi3d_SignOf(anArc);
    aBy = aLeftTurn * aBackTurn > 0.0 ? aLeft.TransitionOnArc() : TopAbs::Reverse(aLeft.TransitionOnArc());
  }
  // the piece after: a surface data of its own, its surface and its curves copies of the piece's
  occ::handle<ChFiDS_SurfData> anAfter = new ChFiDS_SurfData();
  anAfter->Copy(aSD);
  anAfter->ChangeSurf(theDS.AddSurface(TopOpeBRepDS_Surface(
    occ::down_cast<Geom_Surface>(aBlend->Copy()), theDS.Surface(aSD->Surf()).Tolerance())));
  for (int aSide = 1; aSide <= 2; ++aSide)
  {
    ChFiDS_FaceInterference&       anOwn  = anAfter->ChangeInterference(aSide);
    const TopOpeBRepDS_Curve&      aCurve = theDS.Curve(anOwn.LineIndex());
    const occ::handle<Geom_Curve>  aCopy  = occ::down_cast<Geom_Curve>(aCurve.Curve()->Copy());
    anOwn.SetLineIndex(theDS.AddCurve(TopOpeBRepDS_Curve(aCopy, aCurve.Tolerance())));
    anOwn.ChangePCurveOnFace() = occ::down_cast<Geom2d_Curve>(anOwn.PCurveOnFace()->Copy());
    anOwn.ChangePCurveOnSurf() = occ::down_cast<Geom2d_Curve>(anOwn.PCurveOnSurf()->Copy());
  }
  for (int aSide = 1; aSide <= 2; ++aSide)
  {
    ChFiDS_CommonPoint aCut;
    aCut.Reset();
    if (aSide == theOnS)
    {
      aCut.SetArc(theTol3d, anArc, anOnArc, aBy);
      aCut.SetPoint(aBack);
    }
    else
    {
      // the point of the other side at the same walk parameter, on the surface of the blend
      const gp_Pnt2d anOther = anOtherFI.PCurveOnSurf()->Value(aW);
      aCut.SetPoint(aBlend->Value(anOther.X(), anOther.Y()));
    }
    // the interference parameters are the walk's, which is the spine's
    aCut.SetParameter(aW);
    aCut.SetTolerance(theTol3d);
    aSD->ChangeVertex(false, aSide)    = aCut;
    anAfter->ChangeVertex(true, aSide) = aCut;
    aSD->ChangeInterference(aSide).SetLastParameter(aW);
    anAfter->ChangeInterference(aSide).SetFirstParameter(aW);
  }
  aSD->LastSpineParam(aW);
  anAfter->FirstSpineParam(aW);
  theSeq.InsertAfter(theIndex, anAfter);
  if (theOver.RunOff.IsOnArc())
  {
    // the piece on the face laid on it again at once; the far end of the piece off it held the
    // point the side ran off at, now the cut: there the side holds the end of its contact walked on
    const occ::handle<ChFiDS_SurfData>& anOn       = isAway ? aSD : anAfter;
    const occ::handle<ChFiDS_SurfData>& anOff      = isAway ? anAfter : aSD;
    const bool                          anOffFirst = !isAway;
    ChFiDS_CommonPoint&                 aFar       = anOff->ChangeVertex(anOffFirst, theOnS);
    if (aFar.IsOnArc() && aFar.Point().Distance(aBack) <= THE_CUT_REACH * theTol3d)
    {
      const ChFiDS_FaceInterference& anOffFI = anOff->Interference(theOnS);
      const double       aT     = anOffFirst ? anOffFI.FirstParameter() : anOffFI.LastParameter();
      const gp_Pnt2d     anUVOn = anOffFI.PCurveOnSurf()->Value(aT);
      ChFiDS_CommonPoint aPlain;
      aPlain.Reset();
      aPlain.SetPoint(aBlend->Value(anUVOn.X(), anUVOn.Y()));
      aPlain.SetParameter(aT);
      aPlain.SetTolerance(theTol3d);
      aFar = aPlain;
    }
    ChFi3d_SideOn(anOn, theOnS, theDS.AddShape(theOver.Face));
  }
  return true;
}

//! How far the point where a side laid on the face it runs into starts may stand off the surface of
//! the blend next to it, in tolerances of the stripe: the two surfaces are approximations of one
//! blend, each within the tolerance of the walk, so a point of one stands off the other by up to the
//! sum of the two sags of their approximations - set two orders of magnitude over the 3D tolerance
//! of the stripe, below which a point apart from the blend is not taken for one of its own.
static constexpr double THE_STEP_REACH = 100.0;

//! A side laid on the face it runs into whose end stands on the edge it ran off at while its section
//! crosses that face apart from there: the surfaces of the stripe, the surface data at Index and the
//! side OnS of it, the end (IsFirst), the face run off (Over), the face run into (Into), where the
//! section crosses it (At), the side as it was before it was laid there (Old), and the tolerances.
struct ChFi3d_StepAt
{
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& Seq;
  int                                                 Index;
  int                                                 OnS;
  bool                                                IsFirst;
  const ChFi3d_Overflowed&                            Over;
  const TopoDS_Face&                                  Into;
  gp_Pnt                                              At;
  const ChFiDS_FaceInterference&                      Old;
  double                                              Tol3d;
  double                                              Tol2d;
};

//! THE STEP OF A LIP AT THE END OF A SIDE LAID ON THE FACE IT RUNS INTO (theStep): the surface data
//! next to it at that end, on the face run off, has its section at that end cross the face beyond
//! the edge run off at - the end of the lip - between the point of its side on that edge (R) and
//! the point the side laid starts at (P). That piece of its section is the edge it shares with the
//! end of the lip: laid as the step of its end (ChFiDS_SideStep), on its surface and on the face
//! beyond, the face kept on the side away from the material the blend takes off. The end of the
//! side laid moves from R to P, on the edge of the face run into that holds P, its transition read
//! against the one it had at R - the same where the contact crosses its edge the same way, the other
//! where the other way. False, and nothing changed, where the next surface data is not on the face
//! run off at R, its section between R and P leaves the face beyond, or no edge holds P.
static bool ChFi3d_StepOfLip(const ChFi3d_StepAt& theStep, TopOpeBRepDS_DataStructure& theDS)
{
  const int aNext = theStep.IsFirst ? theStep.Index - 1 : theStep.Index + 1;
  if (aNext < 1 || aNext > theStep.Seq.Length())
  {
    return false;
  }
  const occ::handle<ChFiDS_SurfData>& aSD    = theStep.Seq.Value(theStep.Index);
  const occ::handle<ChFiDS_SurfData>& aBy    = theStep.Seq.Value(aNext);
  const ChFiDS_CommonPoint&           anEnd  = aSD->Vertex(theStep.IsFirst, theStep.OnS);
  const ChFiDS_CommonPoint&           aR     = aBy->Vertex(!theStep.IsFirst, theStep.OnS);
  const double                        aTol   = std::max(anEnd.Tolerance(), theStep.Tol3d);
  const ChFiDS_FaceInterference&      aByFI  = aBy->Interference(theStep.OnS);
  if (!anEnd.IsOnArc() || !anEnd.Arc().IsSame(theStep.Over.Edge) || aR.Point().Distance(anEnd.Point()) > aTol
      || aBy->Index(theStep.OnS) != theDS.Shape(theStep.Over.Face) || aByFI.PCurveOnSurf().IsNull()
      || aByFI.PCurveOnFace().IsNull())
  {
    return false;
  }
  // the piece of the section of the next surface data from R to P, on its surface
  const occ::handle<Geom_Surface> aSurf = theDS.Surface(aBy->Surf()).Surface();
  const double                    aByAt = aByFI.Parameter(!theStep.IsFirst);
  const gp_Pnt2d                  aUVR  = aByFI.PCurveOnSurf()->Value(aByAt);
  GeomAPI_ProjectPointOnSurf      aProject(theStep.At, aSurf);
  if (aProject.NbPoints() == 0 || aProject.LowerDistance() > THE_STEP_REACH * aTol)
  {
    return false;
  }
  double aU = 0.0, aV = 0.0;
  aProject.LowerDistanceParameters(aU, aV);
  ChFiDS_CommonPoint aP;
  aP.SetPoint(theStep.At);
  aP.SetTolerance(std::max(aTol, aProject.LowerDistance()));
  occ::handle<Geom_Curve>   aCurve;
  occ::handle<Geom2d_Curve> anOnSurf;
  double                    aFirst = 0.0, aLast = 0.0, aReached = 0.0;
  ChFi3d_ComputeArete(aR, aUVR, aP, gp_Pnt2d(aU, aV), aSurf, aCurve, anOnSurf, aFirst, aLast, theStep.Tol3d,
                      theStep.Tol2d, aReached, 0);
  if (aCurve.IsNull() || anOnSurf.IsNull())
  {
    return false;
  }
  // it lies on the face beyond the edge run off at
  const TopoDS_Face&              aLip     = theStep.Over.Beyond;
  const occ::handle<Geom_Surface> aLipSurf = BRep_Tool::Surface(aLip);
  const double                    aMid     = 0.5 * (aFirst + aLast);
  const gp_Pnt                    aMidAt   = aCurve->Value(aMid);
  GeomAPI_ProjectPointOnSurf      aOnLip(aMidAt, aLipSurf);
  const double                    aReach = std::max(aReached, aP.Tolerance());
  const TopAbs_State              aState = BRepClass_FaceClassifier(aLip, aMidAt, aReach).State();
  if (aOnLip.NbPoints() == 0 || aOnLip.LowerDistance() > aReach || (aState != TopAbs_IN && aState != TopAbs_ON))
  {
    return false;
  }
  double                          aOnLipTol = aReach;
  const occ::handle<Geom2d_Curve> anOnLip   = GeomProjLib::Curve2d(aCurve, aFirst, aLast, aLipSurf, aOnLipTol);
  // the edge of the face run into holding P
  // on the face forward, as the walker sees its edges: a transition on an arc is read against the
  // edge oriented in that face
  const ChFi3d_OnEdge aHolding =
    ChFi3d_EdgeHolding(TopoDS::Face(theStep.Into.Oriented(TopAbs_FORWARD)), theStep.At, aReach);
  if (anOnLip.IsNull() || aHolding.Edge.IsNull())
  {
    return false;
  }
  // the material the blend takes off: on the side of its surface facing out of the face run off
  const gp_Pnt2d aUVOnFace = aByFI.PCurveOnFace()->Value(aByAt);
  gp_Pnt         aPnt;
  gp_Vec         aDU, aDV, aFU, aFV;
  aSurf->D1(aUVR.X(), aUVR.Y(), aPnt, aDU, aDV);
  const gp_Vec aAtR = aDU.Crossed(aDV);
  BRep_Tool::Surface(theStep.Over.Face)->D1(aUVOnFace.X(), aUVOnFace.Y(), aPnt, aFU, aFV);
  const double   aOut   = ChFi3d_SignOf(theStep.Over.Face) * aFU.Crossed(aFV).Dot(aAtR) < 0.0 ? -1.0 : 1.0;
  const gp_Pnt2d aUVMid = anOnSurf->Value(aMid);
  aSurf->D1(aUVMid.X(), aUVMid.Y(), aPnt, aDU, aDV);
  const gp_Vec aRemoved = aDU.Crossed(aDV).Multiplied(aOut);
  // the transition at P against the one at R
  const double aTurnR = ChFi3d_TurnAcross(anEnd.Arc(), theStep.Over.Face, anEnd.ParameterOnArc(), theStep.Old,
                                          theStep.Old.Parameter(theStep.IsFirst))
                        * ChFi3d_SignOf(anEnd.Arc());
  const ChFiDS_FaceInterference& aNew  = aSD->Interference(theStep.OnS);
  const double                   aTurnP = ChFi3d_TurnAcross(aHolding.Edge, theStep.Into, aHolding.Parameter, aNew,
                                                            aNew.Parameter(theStep.IsFirst))
                         * ChFi3d_SignOf(aHolding.Edge);
  if (aTurnR == 0.0 || aTurnP == 0.0)
  {
    return false;
  }
  const TopAbs_Orientation aTransition =
    aTurnR * aTurnP > 0.0 ? anEnd.TransitionOnArc() : TopAbs::Reverse(anEnd.TransitionOnArc());
  ChFiDS_SideStep aLaid;
  aLaid.Face       = theDS.AddShape(aLip);
  aLaid.OnS        = theStep.OnS;
  aLaid.Curve      = aCurve;
  aLaid.OnSurf     = anOnSurf;
  aLaid.OnFace     = anOnLip;
  aLaid.First      = aFirst;
  aLaid.Last       = aLast;
  aLaid.Tolerance  = std::max(aReach, aOnLipTol);
  aLaid.Transition = ChFi3d_KeptTransition(aLip, aCurve, anOnLip, aMid, aRemoved);
  aBy->SetStep(!theStep.IsFirst, aLaid);
  // the end of the side laid, from R to P on its edge (at a vertex of it where P is one)
  const double       aParameter = anEnd.Parameter();
  ChFiDS_CommonPoint aMoved;
  aMoved.Reset();
  TopoDS_Vertex aV1, aV2;
  TopExp::Vertices(aHolding.Edge, aV1, aV2);
  for (const TopoDS_Vertex& aVertex : {aV1, aV2})
  {
    if (!aVertex.IsNull() && BRep_Tool::Pnt(aVertex).Distance(theStep.At) <= aReach + BRep_Tool::Tolerance(aVertex))
    {
      aMoved.SetVertex(aVertex);
    }
  }
  const double anOnEdge = aMoved.IsVertex() ? BRep_Tool::Parameter(aMoved.Vertex(), aHolding.Edge) : aHolding.Parameter;
  aMoved.SetArc(aReach, aHolding.Edge, anOnEdge, aTransition);
  aMoved.SetPoint(aMoved.IsVertex() ? BRep_Tool::Pnt(aMoved.Vertex()) : theStep.At);
  aMoved.SetParameter(aParameter);
  aMoved.SetTolerance(aReach);
  aSD->ChangeVertex(theStep.IsFirst, theStep.OnS) = aMoved;
  return true;
}

//! The outward normal of the plane face theFace; false where it is no plane.
static bool ChFi3d_PlaneNormal(const TopoDS_Face& theFace, gp_Dir& theNormal)
{
  BRepAdaptor_Surface aSurface(theFace, false);
  if (aSurface.GetType() != GeomAbs_Plane)
  {
    return false;
  }
  theNormal = aSurface.Plane().Axis().Direction();
  // a left-handed frame (a mirrored body) has the normal of its surface, X x Y, against its axis
  if (!aSurface.Plane().Position().Direct())
  {
    theNormal.Reverse();
  }
  if (theFace.Orientation() == TopAbs_REVERSED)
  {
    theNormal.Reverse();
  }
  return true;
}

//! The other face of theEdge than theFace, read from the map of the faces of the edges; null where
//! it has none.
static TopoDS_Face ChFi3d_OtherFace(const ChFiDS_Map&  theEFMap,
                                    const TopoDS_Edge& theEdge,
                                    const TopoDS_Face& theFace)
{
  TopoDS_Face aFirst, aSecond;
  ChFi3d_conexfaces(theEdge, aFirst, aSecond, theEFMap);
  if (aFirst.IsSame(theFace))
  {
    return aSecond;
  }
  return aSecond.IsSame(theFace) ? aFirst : TopoDS_Face();
}

//! Whether the section of theSD at the walk parameter theT crosses theFace inside it or on its
//! bounds; the crossing in thePoint.
static bool ChFi3d_SectionInside(const occ::handle<ChFiDS_SurfData>& theSD,
                                 const double                        theT,
                                 const occ::handle<Geom_Surface>&    theBlend,
                                 const TopoDS_Face&                  theFace,
                                 const double                        theTol3d,
                                 const double                        theTol2d,
                                 gp_Pnt&                             thePoint)
{
  ChFiDS_CommonPoint anEnds[2];
  gp_Pnt2d           anUVs[2];
  for (int aS = 0; aS < 2; ++aS)
  {
    anUVs[aS] = theSD->Interference(aS + 1).PCurveOnSurf()->Value(theT);
    anEnds[aS].Reset();
    anEnds[aS].SetPoint(theBlend->Value(anUVs[aS].X(), anUVs[aS].Y()));
  }
  occ::handle<Geom_Curve>   aSection;
  occ::handle<Geom2d_Curve> anOnBlend;
  double                    aFrom = 0.0, aTo = 0.0, aReached = 0.0;
  ChFi3d_ComputeArete(anEnds[0],
                      anUVs[0],
                      anEnds[1],
                      anUVs[1],
                      theBlend,
                      aSection,
                      anOnBlend,
                      aFrom,
                      aTo,
                      theTol3d,
                      theTol2d,
                      aReached,
                      0);
  if (aSection.IsNull())
  {
    return false;
  }
  GeomAPI_IntCS aMeet(new Geom_TrimmedCurve(aSection, aFrom, aTo), BRep_Tool::Surface(theFace));
  if (!aMeet.IsDone())
  {
    return false;
  }
  for (int i = 1; i <= aMeet.NbPoints(); ++i)
  {
    const TopAbs_State aState = BRepClass_FaceClassifier(theFace, aMeet.Point(i), theTol3d).State();
    if (aState == TopAbs_IN || aState == TopAbs_ON)
    {
      thePoint = aMeet.Point(i);
      return true;
    }
  }
  return false;
}

//! THE END OF A STRIPE KEPT ON ITS SURFACES PAST TWO FACES THAT MEET: the surface data at the
//! end theAtFirst of theSeq whose side A ran into an obstacle and is kept past it (its face beyond
//! BA, [`ChFi3d_Overflowed::RunOff`] not on an arc) while its side B ran off past a wall (BB) is
//! cut at the section through the edge BA and BB meet at: from there to the end the sections cross
//! BA out of its bounds, in the body past the wall, and both sides would be cut by faces they no
//! longer reach. The section is found by halving between where it crosses BA inside and where it
//! does not; both sides end there at the point on that edge, which the end closes at
//! (PerformSingularCorner) and the edge is cut at (ChFi3d_FilDS), the part of the edge the blend
//! takes off told by the normal of the blend toward the material taken off (a plate R3 between feet
//! R2: the edge of the side at 60 deg and the boss wall cut at z 6.3637, its part above taken off).
static void ChFi3d_CutAtMeetOfBeyond(NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& theSeq,
                                     const bool                                          theAtFirst,
                                     const TopOpeBRepDS_DataStructure&                   theDS,
                                     const NCollection_List<ChFi3d_Overflowed>& theOverflowed,
                                     const double                               theTol3d,
                                     const double                               theTol2d)
{
  if (theSeq.IsEmpty())
  {
    return;
  }
  const occ::handle<ChFiDS_SurfData>& aSD     = theAtFirst ? theSeq.First() : theSeq.Last();
  const ChFi3d_Overflowed*            anOver1 = ChFi3d_OverflowOf(aSD, 1, theDS, theOverflowed);
  const ChFi3d_Overflowed*            anOver2 = ChFi3d_OverflowOf(aSD, 2, theDS, theOverflowed);
  if (anOver1 == nullptr || anOver2 == nullptr
      || anOver1->RunOff.IsOnArc() == anOver2->RunOff.IsOnArc())
  {
    return;
  }
  const ChFi3d_Overflowed&        anObstacle = anOver1->RunOff.IsOnArc() ? *anOver2 : *anOver1;
  const occ::handle<Geom_Surface> aBlend     = theDS.Surface(aSD->Surf()).Surface();
  ChFiDS_FaceInterference&        aFI1       = aSD->ChangeInterference(1);
  ChFiDS_FaceInterference&        aFI2       = aSD->ChangeInterference(2);
  if (aFI1.PCurveOnSurf().IsNull() || aFI2.PCurveOnSurf().IsNull())
  {
    return;
  }
  // the walk parameters of the inner end (where the section crosses the obstacle's face beyond at
  // the point its side ran into it) and of the outer end, on the side A that ran into it
  const ChFiDS_FaceInterference& aFIA = aSD->Interference(anOver1->RunOff.IsOnArc() ? 2 : 1);
  const double anInner                = theAtFirst ? aFIA.LastParameter() : aFIA.FirstParameter();
  const double anOuter                = theAtFirst ? aFIA.FirstParameter() : aFIA.LastParameter();
  gp_Pnt       aCross;
  if (ChFi3d_SectionInside(aSD, anOuter, aBlend, anObstacle.Beyond, theTol3d, theTol2d, aCross))
  {
    return;
  }
  // just inside the inner end the section crosses the face beyond inside it
  double anIn  = anInner + (anOuter - anInner) * 1.e-3;
  double anOut = anOuter;
  if (!ChFi3d_SectionInside(aSD, anIn, aBlend, anObstacle.Beyond, theTol3d, theTol2d, aCross))
  {
    return;
  }
  for (int k = 0; k < 50 && std::abs(anOut - anIn) > Precision::PConfusion(); ++k)
  {
    const double aMid = 0.5 * (anIn + anOut);
    (ChFi3d_SectionInside(aSD, aMid, aBlend, anObstacle.Beyond, theTol3d, theTol2d, aCross)
       ? anIn
       : anOut)       = aMid;
  }
  const double aW = anIn;
  // the point stands on the edge the two faces beyond meet at: the blend closes there, and the edge
  // is cut there (ChFi3d_FilDS)
  const ChFi3d_OnEdge anOnEdge =
    ChFi3d_EdgeHolding(TopoDS::Face(anObstacle.Beyond.Oriented(TopAbs_FORWARD)),
                       aCross,
                       THE_CUT_REACH * theTol3d);
  // which part of the edge the blend takes off: the part its normal toward the material taken off
  // points along, that normal turned as it is turned at the contact of side A on the face it ran
  // into (the face's outer normal there)
  gp_Pnt                         aPt;
  gp_Vec                         aDU, aDV, aFU, aFV;
  const gp_Pnt2d                 anAtContact = aFIA.PCurveOnSurf()->Value(anInner);
  aBlend->D1(anAtContact.X(), anAtContact.Y(), aPt, aDU, aDV);
  const gp_Vec   aContactNormal = aDU.Crossed(aDV);
  const gp_Pnt2d anOnFaceA =
    ChFi3d_InPeriodOf(anObstacle.Face, aFIA.PCurveOnFace()->Value(anInner));
  BRep_Tool::Surface(anObstacle.Face)->D1(anOnFaceA.X(), anOnFaceA.Y(), aPt, aFU, aFV);
  gp_Vec aFaceOut = aFU.Crossed(aFV);
  if (anObstacle.Face.Orientation() == TopAbs_REVERSED)
  {
    aFaceOut.Reverse();
  }
  const gp_Pnt2d anAtCut = aFIA.PCurveOnSurf()->Value(aW);
  aBlend->D1(anAtCut.X(), anAtCut.Y(), aPt, aDU, aDV);
  gp_Vec aRemovedAt = aDU.Crossed(aDV);
  if (aContactNormal.Dot(aFaceOut) < 0.0)
  {
    aRemovedAt.Reverse();
  }
  TopAbs_Orientation aBy = TopAbs_FORWARD;
  if (!anOnEdge.Edge.IsNull())
  {
    double                        aF = 0.0, aL = 0.0;
    const occ::handle<Geom_Curve> anEdgeCurve = BRep_Tool::Curve(anOnEdge.Edge, aF, aL);
    gp_Vec                        anAlong;
    anEdgeCurve->D1(anOnEdge.Parameter, aPt, anAlong);
    aBy = anAlong.Dot(aRemovedAt) > 0.0 ? TopAbs_REVERSED : TopAbs_FORWARD;
  }
  for (int aSide = 1; aSide <= 2; ++aSide)
  {
    const gp_Pnt2d     anUV = aSD->Interference(aSide).PCurveOnSurf()->Value(aW);
    ChFiDS_CommonPoint aCut;
    aCut.Reset();
    aCut.SetPoint(aBlend->Value(anUV.X(), anUV.Y()));
    if (!anOnEdge.Edge.IsNull())
    {
      aCut.SetArc(theTol3d, anOnEdge.Edge, anOnEdge.Parameter, aBy);
      aCut.SetPoint(aCross);
    }
    aCut.SetParameter(aW);
    aCut.SetTolerance(theTol3d);
    aSD->ChangeVertex(theAtFirst, aSide) = aCut;
    if (theAtFirst)
    {
      aSD->ChangeInterference(aSide).SetFirstParameter(aW);
    }
    else
    {
      aSD->ChangeInterference(aSide).SetLastParameter(aW);
    }
  }
  if (theAtFirst)
  {
    aSD->FirstSpineParam(aW);
  }
  else
  {
    aSD->LastSpineParam(aW);
  }
}

//! THE BLEND KEPT ON ITS SURFACE PAST AN EDGE, CUT BY THE FACE IT RUNS INTO (ChFi3d_KeepSurface):
//! every surface of theStripe whose side touches a face laid on the surface of its face extended
//! (StartSol) is laid against the face its sections cross instead - the face beyond the edge the
//! contact ran off at, or another face bordering its face (a step the blend runs over) - its side
//! the line the blend crosses that face along, so that the blend is cut by that face and the face
//! by the blend. The point at the edge the contact ran off at stays on that edge where the face run
//! into borders it there; apart from it - the end of a deeper lip - it moves to where the section
//! crosses the face run into, and the end of the lip is cut by the blend next to it
//! (ChFi3d_StepOfLip). A side that ran off past a wall ([`ChFi3d_Overflowed::RunOff`]): a surface
//! data at an end of the stripe lying past the wall goes, a contact leaving its face is cut where
//! it leaves, the wall buried past a concave edge is laid bare where the material was, and the end
//! where the two sides meet on the wall is that point. A side whose sections cross no such face is
//! refused.
static void ChFi3d_LayOnBeyond(const occ::handle<ChFiDS_Stripe>&                theStripe,
                               TopOpeBRepDS_DataStructure&                      theDS,
                               const ChFiDS_Map&                                theEFMap,
                               const NCollection_List<ChFi3d_Overflowed>&       theOverflowed,
                               const double                                     theTol3d,
                               const double                                     theTol2d)
{
  if (theOverflowed.IsEmpty())
  {
    return;
  }
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& aSeq =
    theStripe->ChangeSetOfSurfData()->ChangeSequence();
  // a surface data at an end of the stripe whose one side ran off past a wall while its other side
  // rolls on the wall itself lies past the wall: the blend ended at it
  for (const bool atFirst : {true, false})
  {
    while (aSeq.Length() > 1)
    {
      const occ::handle<ChFiDS_SurfData>& anEnd  = atFirst ? aSeq.First() : aSeq.Last();
      bool                                isPast = false;
      for (int aOnS = 1; aOnS <= 2 && !isPast; ++aOnS)
      {
        const ChFi3d_Overflowed* anOver = ChFi3d_OverflowOf(anEnd, aOnS, theDS, theOverflowed);
        isPast = anOver != nullptr && anOver->RunOff.IsOnArc()
                 && theDS.Shape(anEnd->Index(3 - aOnS)).IsSame(anOver->Beyond);
      }
      if (!isPast)
      {
        break;
      }
      aSeq.Remove(atFirst ? 1 : aSeq.Length());
    }
  }
  // an end kept past two faces beyond that meet is cut where its sections reach their edge
  ChFi3d_CutAtMeetOfBeyond(aSeq, true, theDS, theOverflowed, theTol3d, theTol2d);
  ChFi3d_CutAtMeetOfBeyond(aSeq, false, theDS, theOverflowed, theTol3d, theTol2d);
  // first every side whose contact comes back onto its face, on both sides of every surface data:
  // laid on that face again, or the surface data cut where it comes back - before any side is laid
  // against the face it runs into, whose curve no longer runs on the walk's parameter
  for (int anIndex = 1; anIndex <= aSeq.Length(); ++anIndex)
  {
    const occ::handle<ChFiDS_SurfData>& aSD = aSeq.Value(anIndex);
    for (int aOnS = 1; aOnS <= 2; ++aOnS)
    {
      const ChFi3d_Overflowed* anOver = ChFi3d_OverflowOf(aSD, aOnS, theDS, theOverflowed);
      if (anOver == nullptr)
      {
        continue;
      }
      switch (ChFi3d_ContactOn(aSD, aOnS, *anOver, theTol2d))
      {
        case ChFi3d_Contact::Back:
          ChFi3d_SideOn(aSD, aOnS, theDS.AddShape(anOver->Face));
          break;
        case ChFi3d_Contact::Returns:
          if (!ChFi3d_CutAtReturn(aSeq, anIndex, ChFi3d_Return{aOnS, anOver, theTol3d}, theDS))
          {
            throw Standard_Failure("the blend kept on its surface comes back onto its face where it cannot be cut");
          }
          break;
        case ChFi3d_Contact::LeavesOnce:
          if (!ChFi3d_CutAtReturn(aSeq,
                                  anIndex,
                                  ChFi3d_Return{aOnS, anOver, theTol3d, ChFi3d_ReturnWay::Away},
                                  theDS))
          {
            throw Standard_Failure(
              "the blend kept on its surface leaves its face where it cannot be cut");
          }
          break;
        case ChFi3d_Contact::Leaves:
          throw Standard_Failure("the blend kept on its surface leaves its face and comes back more than once");
        case ChFi3d_Contact::Off:
          break;
      }
    }
  }
  for (int anIndex = 1; anIndex <= aSeq.Length(); ++anIndex)
  {
    const occ::handle<ChFiDS_SurfData>& aSD = aSeq.Value(anIndex);
    for (int aOnS = 1; aOnS <= 2; ++aOnS)
    {
      const ChFi3d_Overflowed* anOver = ChFi3d_OverflowOf(aSD, aOnS, theDS, theOverflowed);
      if (anOver == nullptr)
      {
        continue;
      }
      const occ::handle<Geom_Surface> aBlend = theDS.Surface(aSD->Surf()).Surface();
      // the faces it may run into: the one beyond the edge, then every face bordering its face but
      // the other face of the blend
      NCollection_List<TopoDS_Shape> aCandidates;
      aCandidates.Append(anOver->Beyond);
      const TopoDS_Shape& anOther = theDS.Shape(aSD->Index(3 - aOnS));
      for (TopExp_Explorer anEdges(anOver->Face, TopAbs_EDGE); anEdges.More(); anEdges.Next())
      {
        if (!theEFMap.Contains(anEdges.Current()))
        {
          continue;
        }
        for (NCollection_List<TopoDS_Shape>::Iterator aBy(theEFMap(anEdges.Current())); aBy.More(); aBy.Next())
        {
          if (!aBy.Value().IsSame(anOver->Face) && !aBy.Value().IsSame(anOther))
          {
            aCandidates.Append(aBy.Value());
          }
        }
      }
      TopoDS_Face                aBeyondFace;
      NCollection_Array1<double> aStart(1, 4), anEnd(1, 4);
      gp_Pnt                     aStartAt, anEndAt;
      // crossed inside a face first, every candidate; a side that ran off past a wall then takes a
      // crossing on the surface of one beyond its bounds, where it is buried in the body
      for (const ChFi3d_Crossing aWhere : {ChFi3d_Crossing::Inside, ChFi3d_Crossing::OnItsSurface})
      {
        if (aWhere == ChFi3d_Crossing::OnItsSurface && !anOver->RunOff.IsOnArc())
        {
          continue;
        }
        for (NCollection_List<TopoDS_Shape>::Iterator aTry(aCandidates);
             aTry.More() && aBeyondFace.IsNull();
             aTry.Next())
        {
          const TopoDS_Face& aCandidate = TopoDS::Face(aTry.Value());
          if (ChFi3d_SectionMeets(aSD,
                                  true,
                                  aBlend,
                                  aCandidate,
                                  theTol3d,
                                  theTol2d,
                                  aWhere,
                                  aStart,
                                  aStartAt)
              && ChFi3d_SectionMeets(aSD,
                                     false,
                                     aBlend,
                                     aCandidate,
                                     theTol3d,
                                     theTol2d,
                                     aWhere,
                                     anEnd,
                                     anEndAt))
          {
            aBeyondFace = aCandidate;
          }
        }
      }
      if (aBeyondFace.IsNull())
      {
        throw Standard_Failure("the blend kept on its surface cuts no face it runs into");
      }
      const occ::handle<Geom_Surface> aBeyond = BRep_Tool::Surface(aBeyondFace);
      occ::handle<Geom_Curve>   aLine;
      occ::handle<Geom2d_Curve> anOnBlend, anOnBeyond;
      double                    aReached = 0.0;
      if (!ChFi3d_ComputeCurves(new GeomAdaptor_Surface(aBlend),
                                new GeomAdaptor_Surface(aBeyond),
                                aStart,
                                anEnd,
                                aLine,
                                anOnBlend,
                                anOnBeyond,
                                theTol3d,
                                theTol2d,
                                aReached,
                                false))
      {
        throw Standard_Failure("the blend kept on its surface does not cut the face beyond");
      }
      // the part of the face beyond the blend takes off lies on the side the blend faces out to:
      // the side of the material taken off, read at the contact the side had on the extended face
      const ChFiDS_FaceInterference anOld = aSD->Interference(aOnS);
      const double aMidOld = 0.5 * (anOld.FirstParameter() + anOld.LastParameter());
      const gp_Pnt2d anOldOnBlend = anOld.PCurveOnSurf()->Value(aMidOld);
      gp_Pnt aContact;
      gp_Vec aDU, aDV;
      aBlend->D1(anOldOnBlend.X(), anOldOnBlend.Y(), aContact, aDU, aDV);
      gp_Vec aBlendNormal = aDU.Crossed(aDV);
      const gp_Pnt2d anOldOnFace = anOld.PCurveOnFace()->Value(aMidOld);
      gp_Pnt aOnFace;
      gp_Vec aFU, aFV;
      BRep_Tool::Surface(anOver->Face)->D1(anOldOnFace.X(), anOldOnFace.Y(), aOnFace, aFU, aFV);
      gp_Vec aFaceOut = aFU.Crossed(aFV);
      if (anOver->Face.Orientation() == TopAbs_REVERSED)
      {
        aFaceOut.Reverse();
      }
      const bool     isFlipped    = aBlendNormal.Dot(aFaceOut) < 0.0;
      const double   aMid = 0.5 * (aLine->FirstParameter() + aLine->LastParameter());
      const gp_Pnt2d anOnBlendMid = anOnBlend->Value(aMid);
      gp_Pnt         aMidAt;
      aBlend->D1(anOnBlendMid.X(), anOnBlendMid.Y(), aMidAt, aDU, aDV);
      gp_Vec aRemoved = aDU.Crossed(aDV);
      // the normal of the blend is one field over its surface: turned as it is turned at the
      // contact, not by its product with the normal there - across a section of more than a quarter
      // turn (a ball of 3 from the plate's side up past the side at 60 deg, the wall crossed 0.48
      // of the way) that product changes its sign (-0.4837) while the field does not
      if (isFlipped)
      {
        aRemoved.Reverse();
      }
      ChFiDS_FaceInterference& anFI = aSD->ChangeInterference(aOnS);
      TopAbs_Orientation       aKeptBy =
        ChFi3d_KeptTransition(aBeyondFace, aLine, anOnBeyond, aMid, aRemoved);
      // the material taken off stands outside a wall the side ran off past over a concave edge
      // (buried in the body there): the wall is laid bare where the material was, not cut away.
      // Told by the edge, not by the normal of the wall against the material taken off: that
      // product is +0.058 on an end of the plate rounded R2 between feet R0.5, and +0.0495 and
      // -0.2857 on two pieces of one end of the plate rounded R3 between feet R1 - one sign for one
      // wall it is not
      if (anOver->RunOff.IsOnArc()
          && ChFi3d::DefineConnectType(anOver->Edge, anOver->Face, anOver->Beyond, 1.e-6, false)
               == ChFiDS_Concave)
      {
        aKeptBy = TopAbs::Reverse(aKeptBy);
      }
      anFI.SetInterference(theDS.AddCurve(TopOpeBRepDS_Curve(aLine, std::max(aReached, theTol3d))),
                           aKeptBy,
                           anOnBeyond,
                           anOnBlend);
      anFI.SetFirstParameter(aLine->FirstParameter());
      anFI.SetLastParameter(aLine->LastParameter());
      if (aOnS == 1)
      {
        aSD->ChangeIndexOfS1(theDS.AddShape(aBeyondFace));
        aSD->SetIndexOfC1(0);
      }
      else
      {
        aSD->ChangeIndexOfS2(theDS.AddShape(aBeyondFace));
        aSD->SetIndexOfC2(0);
      }
      // the ends of the side: where the sections cross the face beyond; an end on an edge of its face
      // (where the contact ran off, or where it comes back) stays on it
      for (const bool isFirst : {true, false})
      {
        ChFiDS_CommonPoint& anEnd = aSD->ChangeVertex(isFirst, aOnS);
        if (anEnd.IsOnArc())
        {
          // the side ends on that edge where the face it runs into borders the edge there; a step
          // apart from it - the end of a lip - is the edge the blend next to it shares with the end
          // of the lip, and the side starts where its section crosses the face it runs into
          const gp_Pnt aCrossing = isFirst ? aStartAt : anEndAt;
          if (anEnd.Point().Distance(aCrossing) > std::max(anEnd.Tolerance(), theTol3d)
              && !ChFi3d_StepOfLip(
                ChFi3d_StepAt{aSeq, anIndex, aOnS, isFirst, *anOver, aBeyondFace, aCrossing, anOld, theTol3d, theTol2d},
                theDS))
          {
            throw Standard_Failure(
              "the blend kept on its surface runs into a face apart from the edge it runs off at");
          }
          continue;
        }
        const double aParameter = anEnd.Parameter();
        anEnd.Reset();
        anEnd.SetPoint(isFirst ? aStartAt : anEndAt);
        anEnd.SetParameter(aParameter);
        anEnd.SetTolerance(std::max(aReached, theTol3d));
        // the face run into closes the blend where the other side meets it: the end is that point
        const ChFiDS_CommonPoint& anOtherEnd = aSD->Vertex(isFirst, 3 - aOnS);
        if (anOver->RunOff.IsOnArc()
            && anOtherEnd.Point().Distance(anEnd.Point())
                 <= std::max(anEnd.Tolerance(), anOtherEnd.Tolerance()))
        {
          anEnd.SetPoint(anOtherEnd.Point());
        }
      }
    }
  }
}
//=================================================================================================

void ChFi3d_Builder::PerformSetOfSurf(occ::handle<ChFiDS_Stripe>& Stripe, const bool Simul)
{
  TopOpeBRepDS_DataStructure& DStr = myDS->ChangeDS();

  const occ::handle<ChFiDS_Spine>& sp = Stripe->Spine();
  int                              SI = ChFi3d_SolidIndex(sp, DStr, myESoMap, myEShMap);
  Stripe->SetSolidIndex(SI);
  if (!sp->SplitDone())
  {
    PerformSetOfKPart(Stripe, Simul);
  }

  PerformSetOfKGen(Stripe, Simul);

  if (!Simul)
  {
    ChFi3d_LayOnBeyond(Stripe, DStr, myEFMap, myOverflowed, tolapp3d, tol2d);
    ChFi3d_EndStoppedAtPoint(Stripe, DStr, tolesp, tolapp3d);
    ChFi3d_EndRanOutToPoint(Stripe,
                            RanOutAlongTheEdge(Stripe, true),
                            RanOutAlongTheEdge(Stripe, false));
    ChFi3d_EndAtTheFold(Stripe,
                        DStr,
                        myRunOutCuts.Contains(Stripe->Spine()->FirstVertex()),
                        myRunOutCuts.Contains(Stripe->Spine()->LastVertex()));
    ChFi3d_PerformStoppedEnd(Stripe, DStr, myEFMap, myVDataMap, myEVIMap, tolesp, tolapp3d, tol2d, myCapSurfaces);
    ChFi3d_MakeExtremities(Stripe, DStr, myEFMap, tolapp3d, tol2d);
  }
}

//=================================================================================================
// A ROUNDING KEPT ON ITS EDGE WIDER THAN ITS FACE ROLLS ON THE FAR EDGE: the cylinder of a straight
// edge between two planes whose contact line on one plane T lies past a straight edge E of T
// parallel to the spine is laid again to roll on E, still touching the other plane F, the ball's
// section an arc of R from its contact on F to E, not tangent at E; T is eaten whole and the face
// beyond E keeps E. Past both far edges the arc runs through both and touches neither face. On a
// wall 20 x 2 x 10 its top front edge R2.02 keeps 382.490747 mm^3, a cube of 10 R12 721.832174,
// both as the closed form (A = (R + w) s / 2 - R^2 acos((R - w) / R) / 2, s^2 = R^2 - (R - w)^2)
// gives them. A concave edge rolls likewise from the air, its fill the mirror of a convex removal:
// a bottom edge of a slot 4 wide and 3 deep in a block 20 x 10 x 10 R4.01 keeps 1910.197446. Over
// 3020 runs of slots 2 to 6 wide and 3 to 5 deep, R 1 to 10, every bottom and wall-top edge alone,
// as is, mirrored, turned, and mirrored and turned, and 576 of boxes, every result is sound and
// within 1e-6 of the closed form.

//! The straight edge of theFace other than theSpine, parallel to theAlong, nearest theNear, and the
//! point of its line across from theOn; false where the face has none.
static bool ChFi3d_FarEdgeOf(const TopoDS_Face& theFace,
                             const TopoDS_Edge& theSpine,
                             const gp_Dir&      theAlong,
                             const gp_Pnt&      theNear,
                             const gp_Pnt&      theOn,
                             TopoDS_Edge&       theEdge,
                             gp_Pnt&            theAt)
{
  double aBest = RealLast();
  for (TopExp_Explorer anExp(theFace, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
    if (anEdge.IsSame(theSpine))
    {
      continue;
    }
    BRepAdaptor_Curve aCurve(anEdge);
    if (aCurve.GetType() != GeomAbs_Line
        || !aCurve.Line().Direction().IsParallel(theAlong, Precision::Angular()))
    {
      continue;
    }
    const double aDistance = aCurve.Line().Distance(theNear);
    if (aDistance < aBest)
    {
      aBest   = aDistance;
      theEdge = anEdge;
      theAt   = ElCLib::Value(ElCLib::Parameter(aCurve.Line(), theOn), aCurve.Line());
    }
  }
  return !theEdge.IsNull();
}

//! A plane the arc of a roll must not pass: a point of it and its outward normal.
struct ChFi3d_Bound
{
  gp_Pnt At;
  gp_Dir Out;
};

//! The bound of the plane face beyond theEdge (the other face of theEdge than theFace), facing away
//! from theInside, added to theBounds; a face beyond that is no plane adds none.
static void ChFi3d_BoundBeyond(const ChFiDS_Map&          theEFMap,
                               const TopoDS_Edge&         theEdge,
                               const TopoDS_Face&         theFace,
                               const gp_Pnt&              theAt,
                               const gp_Pnt&              theInside,
                               std::vector<ChFi3d_Bound>& theBounds)
{
  const TopoDS_Face aBeyond = ChFi3d_OtherFace(theEFMap, theEdge, theFace);
  gp_Dir            anOut;
  if (!aBeyond.IsNull() && ChFi3d_PlaneNormal(aBeyond, anOut))
  {
    // the arc stays on the side of the plane beyond E where theFace runs from it (theInside, on the
    // spine): behind a convex E, in front of a concave one
    if (gp_Vec(theAt, theInside).Dot(gp_Vec(anOut)) > 0.0)
    {
      anOut.Reverse();
    }
    theBounds.push_back(ChFi3d_Bound{theAt, anOut});
  }
}

//! Whether the arc of the cylinder theAxis, theRadius from 0 to theTo stays behind every bound: no
//! point of it in front of a plane, and at an end lying on a plane the arc leaving it goes behind
//! the plane, told by its tangent there exactly.
static bool ChFi3d_ArcWithin(const gp_Ax3&                    theAxis,
                             const double                     theRadius,
                             const double                     theTo,
                             const std::vector<ChFi3d_Bound>& theBounds)
{
  constexpr int aStations = 64;
  for (const ChFi3d_Bound& aBound : theBounds)
  {
    for (int k = 0; k <= aStations; ++k)
    {
      const double aU = theTo * k / aStations;
      gp_Pnt       aP;
      gp_Vec       aDu, aDv;
      ElSLib::CylinderD1(aU, 0.0, theAxis, theRadius, aP, aDu, aDv);
      const double anAhead = gp_Vec(aBound.At, aP).Dot(gp_Vec(aBound.Out));
      if (anAhead > Precision::Confusion())
      {
        return false;
      }
      // an end on the plane: the arc goes on from it into the arc, forward at 0, backward at theTo
      const bool isEnd = k == 0 || k == aStations;
      if (isEnd && std::abs(anAhead) <= Precision::Confusion())
      {
        const gp_Vec aGoing = k == 0 ? aDu : aDu.Reversed();
        if (aGoing.Dot(gp_Vec(aBound.Out)) > Precision::Angular() * aGoing.Magnitude())
        {
          return false;
        }
      }
    }
  }
  return true;
}

//! The side theSide of theSD laid again on the line through theAt along theAlong, on the plane
//! theFace and at theU of its cylinder; its transition kept.
static void ChFi3d_LaySideOnLine(TopOpeBRepDS_DataStructure&         theDS,
                                 const occ::handle<ChFiDS_SurfData>& theSD,
                                 const int                           theSide,
                                 const TopoDS_Face&                  theFace,
                                 const gp_Pnt&                       theAt,
                                 const gp_Dir&                       theAlong,
                                 const double                        theU)
{
  BRepAdaptor_Surface aSurface(theFace);
  const gp_Pln        aPlane = aSurface.Plane();
  double              aU = 0.0, aV = 0.0;
  ElSLib::PlaneParameters(aPlane.Position(), theAt, aU, aV);
  const gp_Dir2d           aDir(gp_Vec(theAlong).Dot(gp_Vec(aPlane.Position().XDirection())),
                                gp_Vec(theAlong).Dot(gp_Vec(aPlane.Position().YDirection())));
  occ::handle<Geom2d_Line> anOnFace = new Geom2d_Line(gp_Pnt2d(aU, aV), aDir);
  occ::handle<Geom_Line>   aLine    = new Geom_Line(gp_Lin(theAt, theAlong));
  const TopAbs_Orientation aTransit = theSD->Interference(theSide).Transition();
  theSD->ChangeInterference(theSide).SetInterference(
    ChFiKPart_IndexCurveInDS(aLine, theDS),
    aTransit,
    anOnFace,
    new Geom2d_Line(gp_Pnt2d(theU, 0.0), gp::DY2d()));
}

//! The cylinder theRoll laid as the surface of theSD, its orientation turned where its normal no
//! longer looks away from its axis as the one it replaces at theOldU did.
static void ChFi3d_LayRoll(TopOpeBRepDS_DataStructure&                 theDS,
                           const occ::handle<ChFiDS_SurfData>&         theSD,
                           const occ::handle<Geom_CylindricalSurface>& theOld,
                           const double                                theOldU,
                           const occ::handle<Geom_CylindricalSurface>& theRoll,
                           const double                                theNewU)
{
  const auto anAway = [](const occ::handle<Geom_CylindricalSurface>& theCyl, const double theU) {
    gp_Pnt aP;
    gp_Vec aDu, aDv;
    ElSLib::CylinderD1(theU, 0.0, theCyl->Position(), theCyl->Radius(), aP, aDu, aDv);
    return aDu.Crossed(aDv).Dot(gp_Vec(theCyl->Position().Location(), aP)) > 0.0;
  };
  if (anAway(theOld, theOldU) != anAway(theRoll, theNewU))
  {
    theSD->ChangeOrientation() = TopAbs::Reverse(theSD->Orientation());
  }
  theSD->ChangeSurf(ChFiKPart_IndexSurfaceInDS(theRoll, theDS));
}

//! What a roll of a rounding is laid from: the cylinder, its two plane faces with their outward
//! normals, the spine edge, and where each side touches its plane now.
struct ChFi3d_RollAsk
{
  occ::handle<Geom_CylindricalSurface> Cylinder;
  TopoDS_Face                          Faces[3];
  gp_Dir                               Outs[3];
  gp_Pnt                               Contacts[3];
  double                               Us[3];
  TopoDS_Edge                          Spine;
};

//! The side theT of the roll theAsk rolled on the far edge of its face, the other side touching its
//! plane; false, theSD untouched, where its face has no far edge between the spine and the
//! contact, the new contact leaves the other face, or the arc passes a plane it is bounded by.
static bool ChFi3d_RollOneSide(TopOpeBRepDS_DataStructure&         theDS,
                               const ChFiDS_Map&                   theEFMap,
                               const occ::handle<ChFiDS_SurfData>& theSD,
                               const ChFi3d_RollAsk&               theAsk,
                               const int                           theT)
{
  const int    aF    = 3 - theT;
  const double aR    = theAsk.Cylinder->Radius();
  const gp_Ax3 anOld = theAsk.Cylinder->Position();
  const gp_Dir anA   = anOld.Direction();
  const gp_Pnt aC0   = anOld.Location();
  TopoDS_Edge  anE;
  gp_Pnt       anE0;
  if (!ChFi3d_FarEdgeOf(theAsk.Faces[theT],
                        theAsk.Spine,
                        anA,
                        theAsk.Contacts[theT],
                        aC0,
                        anE,
                        anE0))
  {
    return false;
  }
  // E bounds the face between the spine and the contact: nearer the spine than the contact is
  BRepAdaptor_Curve aSpine(theAsk.Spine);
  if (aSpine.Line().Distance(anE0)
      >= aSpine.Line().Distance(theAsk.Contacts[theT]) - Precision::Confusion())
  {
    return false;
  }
  // the centre: R off F, along F's contact line moved, and R from E, on the side of the body
  const gp_Vec anIntoF(theAsk.Contacts[aF], aC0);
  const gp_Vec anIntoT(theAsk.Contacts[theT], aC0);
  const gp_Dir aSlide(gp_Vec(anA).Crossed(anIntoF));
  const gp_Vec aW(anE0, aC0);
  const double aB = aW.Dot(gp_Vec(aSlide)), aDisc = aB * aB - (aW.SquareMagnitude() - aR * aR);
  if (aDisc < 0.0)
  {
    return false;
  }
  const gp_Pnt      aC1  = aC0.Translated(gp_Vec(aSlide) * (-aB + std::sqrt(aDisc)));
  const gp_Pnt      aC2  = aC0.Translated(gp_Vec(aSlide) * (-aB - std::sqrt(aDisc)));
  const gp_Pnt      aC   = gp_Vec(anE0, aC1).Dot(anIntoT) > 0.0 ? aC1 : aC2;
  const gp_Pnt      aOnF = aC.Translated(-anIntoF);
  BRepAdaptor_Curve aSpineCurve(theAsk.Spine);
  const gp_Pnt      aMid =
    aSpineCurve.Value(0.5 * (aSpineCurve.FirstParameter() + aSpineCurve.LastParameter()));
  const gp_Pnt aOnFThere = aOnF.Translated(gp_Vec(anA) * gp_Vec(aOnF, aMid).Dot(gp_Vec(anA)));
  if (BRepClass_FaceClassifier(theAsk.Faces[aF], aOnFThere, Precision::Confusion()).State()
      == TopAbs_OUT)
  {
    return false;
  }
  gp_Ax3       aNew(aC, anA, gp_Dir(gp_Vec(aC, theT == 1 ? anE0 : aOnF)));
  const gp_Pnt anOther = theT == 1 ? aOnF : anE0;
  double       aU2 = 0.0, aV2 = 0.0;
  ElSLib::CylinderParameters(aNew, aR, anOther, aU2, aV2);
  if (aU2 > M_PI)
  {
    aNew.YReverse();
    ElSLib::CylinderParameters(aNew, aR, anOther, aU2, aV2);
  }
  std::vector<ChFi3d_Bound> aBounds = {ChFi3d_Bound{theAsk.Contacts[1], theAsk.Outs[1]},
                                       ChFi3d_Bound{theAsk.Contacts[2], theAsk.Outs[2]}};
  ChFi3d_BoundBeyond(theEFMap,
                     anE,
                     theAsk.Faces[theT],
                     anE0,
                     ElCLib::Value(ElCLib::Parameter(aSpine.Line(), anE0), aSpine.Line()),
                     aBounds);
  if (!ChFi3d_ArcWithin(aNew, aR, aU2, aBounds))
  {
    return false;
  }
  const double aUT = theT == 1 ? 0.0 : aU2;
  const double aUF = theT == 1 ? aU2 : 0.0;
  ChFi3d_LayRoll(theDS,
                 theSD,
                 theAsk.Cylinder,
                 theAsk.Us[aF],
                 new Geom_CylindricalSurface(aNew, aR),
                 aUF);
  ChFi3d_LaySideOnLine(theDS, theSD, aF, theAsk.Faces[aF], aOnF, anA, aUF);
  ChFi3d_LaySideOnLine(theDS,
                       theSD,
                       theT,
                       theAsk.Faces[theT],
                       anE0.Translated(gp_Vec(anA) * gp_Vec(anE0, aC).Dot(gp_Vec(anA))),
                       anA,
                       aUT);
  return true;
}

//! The roll theAsk laid through the far edges of both faces, touching neither; false, theSD
//! untouched, where a face has no far edge, the chord is longer than the diameter, or the arc
//! passes a plane it is bounded by.
static bool ChFi3d_RollBothSides(TopOpeBRepDS_DataStructure&         theDS,
                                 const ChFiDS_Map&                   theEFMap,
                                 const occ::handle<ChFiDS_SurfData>& theSD,
                                 const ChFi3d_RollAsk&               theAsk)
{
  const double aR    = theAsk.Cylinder->Radius();
  const gp_Ax3 anOld = theAsk.Cylinder->Position();
  const gp_Dir anA   = anOld.Direction();
  const gp_Pnt aC0   = anOld.Location();
  TopoDS_Edge  anEs[3];
  gp_Pnt       anAts[3];
  for (const int aS : {1, 2})
  {
    if (!ChFi3d_FarEdgeOf(theAsk.Faces[aS],
                          theAsk.Spine,
                          anA,
                          theAsk.Contacts[aS],
                          aC0,
                          anEs[aS],
                          anAts[aS]))
    {
      return false;
    }
  }
  const gp_Vec aChord(anAts[1], anAts[2]);
  const double aHalf = aChord.Magnitude() / 2.0;
  if (aHalf > aR)
  {
    return false;
  }
  BRepAdaptor_Curve aSpine(theAsk.Spine);
  const gp_Pnt      aCorner   = ElCLib::Value(ElCLib::Parameter(aSpine.Line(), aC0), aSpine.Line());
  const gp_Pnt      aMidChord = anAts[1].Translated(aChord * 0.5);
  gp_Vec            aPerp     = gp_Vec(anA).Crossed(aChord).Normalized();
  if (aPerp.Dot(gp_Vec(aCorner, aMidChord)) < 0.0)
  {
    aPerp.Reverse();
  }
  const gp_Pnt aC = aMidChord.Translated(aPerp * std::sqrt(aR * aR - aHalf * aHalf));
  gp_Ax3       aNew(aC, anA, gp_Dir(gp_Vec(aC, anAts[1])));
  double       aU2 = 0.0, aV2 = 0.0;
  ElSLib::CylinderParameters(aNew, aR, anAts[2], aU2, aV2);
  if (aU2 > M_PI)
  {
    aNew.YReverse();
    ElSLib::CylinderParameters(aNew, aR, anAts[2], aU2, aV2);
  }
  std::vector<ChFi3d_Bound> aBounds = {ChFi3d_Bound{theAsk.Contacts[1], theAsk.Outs[1]},
                                       ChFi3d_Bound{theAsk.Contacts[2], theAsk.Outs[2]}};
  ChFi3d_BoundBeyond(theEFMap,
                     anEs[1],
                     theAsk.Faces[1],
                     anAts[1],
                     ElCLib::Value(ElCLib::Parameter(aSpine.Line(), anAts[1]), aSpine.Line()),
                     aBounds);
  ChFi3d_BoundBeyond(theEFMap,
                     anEs[2],
                     theAsk.Faces[2],
                     anAts[2],
                     ElCLib::Value(ElCLib::Parameter(aSpine.Line(), anAts[2]), aSpine.Line()),
                     aBounds);
  if (!ChFi3d_ArcWithin(aNew, aR, aU2, aBounds))
  {
    return false;
  }
  const double aUs[3] = {0.0, 0.0, aU2};
  ChFi3d_LayRoll(theDS,
                 theSD,
                 theAsk.Cylinder,
                 theAsk.Us[1],
                 new Geom_CylindricalSurface(aNew, aR),
                 0.0);
  for (const int aS : {1, 2})
  {
    const gp_Pnt anAt = anAts[aS].Translated(gp_Vec(anA) * gp_Vec(anAts[aS], aC).Dot(gp_Vec(anA)));
    ChFi3d_LaySideOnLine(theDS, theSD, aS, theAsk.Faces[aS], anAt, anA, aUs[aS]);
  }
  return true;
}

//! Where a contact line of a side stands against its face along the whole spine.
enum class ChFi3d_ContactStands
{
  On,
  Off,
  Partly
};

//! How many of the start, the middle and the end of theSpine the contact line theContact, carried
//! along theAxis to them, lies off the plane face theFace at: classified in the parameters of the
//! plane by the face's classifier, made once a face (six classifications of a stripe against
//! every edge of its face were a third of rounding every top edge of a plate of 8 x 8 pockets).
static int ChFi3d_ContactOffAt(ChFi3d_FaceTools&        theTools,
                               const TopoDS_Face&       theFace,
                               const gp_Pnt&            theContact,
                               const BRepAdaptor_Curve& theSpine,
                               const gp_Dir&            theAxis)
{
  const gp_Pln aPlane = BRepAdaptor_Surface(theFace, false).Plane();
  int          anOff  = 0;
  for (const double aShare : {0.0, 0.5, 1.0})
  {
    const gp_Pnt aSpineAt = theSpine.Value(
      theSpine.FirstParameter() + aShare * (theSpine.LastParameter() - theSpine.FirstParameter()));
    const gp_Pnt aThere =
      theContact.Translated(gp_Vec(theAxis) * gp_Vec(theContact, aSpineAt).Dot(gp_Vec(theAxis)));
    double aU = 0.0, aV = 0.0;
    ElSLib::Parameters(aPlane, aThere, aU, aV);
    if (theTools.StateOn(theFace, gp_Pnt2d(aU, aV)) == TopAbs_OUT)
    {
      ++anOff;
    }
  }
  return anOff;
}

//! How the axis of a rounding leans against the planes of its faces.
enum class ChFi3d_Lean
{
  //! Behind both: a convex edge, the axis inside the body.
  Convex,
  //! In front of both: a concave edge, the axis in the air.
  Concave,
  //! Either way: no roll and no cut.
  Mixed
};

//! How the axis through theAxisAt leans against the planes theOuts[1], theOuts[2] at theContacts;
//! a concave lean turns both normals, so an arc kept behind them is kept in front of both faces.
static ChFi3d_Lean ChFi3d_LeanOf(const gp_Pnt  theContacts[3],
                                 const gp_Pnt& theAxisAt,
                                 gp_Dir        theOuts[3])
{
  int aBehind = 0, anAhead = 0;
  for (const int aS : {1, 2})
  {
    const double aLean = gp_Vec(theContacts[aS], theAxisAt).Dot(gp_Vec(theOuts[aS]));
    aBehind += aLean < 0.0 ? 1 : 0;
    anAhead += aLean > 0.0 ? 1 : 0;
  }
  if (anAhead == 2)
  {
    theOuts[1].Reverse();
    theOuts[2].Reverse();
    return ChFi3d_Lean::Concave;
  }
  return aBehind == 2 ? ChFi3d_Lean::Convex : ChFi3d_Lean::Mixed;
}

static bool ChFi3d_RollOnFarEdge(TopOpeBRepDS_DataStructure&         theDS,
                                 const ChFiDS_Map&                   theEFMap,
                                 const occ::handle<ChFiDS_SurfData>& theSD,
                                 const TopoDS_Face&                  theF1,
                                 const TopoDS_Face&                  theF2,
                                 const TopoDS_Edge&                  theSpineEdge,
                                 ChFi3d_FaceTools&                   theTools)
{
  ChFi3d_RollAsk anAsk;
  anAsk.Cylinder = occ::down_cast<Geom_CylindricalSurface>(theDS.Surface(theSD->Surf()).Surface());
  anAsk.Faces[1] = theF1;
  anAsk.Faces[2] = theF2;
  anAsk.Spine    = theSpineEdge;
  BRepAdaptor_Curve aSpine(theSpineEdge);
  if (anAsk.Cylinder.IsNull() || aSpine.GetType() != GeomAbs_Line
      || !ChFi3d_PlaneNormal(theF1, anAsk.Outs[1]) || !ChFi3d_PlaneNormal(theF2, anAsk.Outs[2]))
  {
    return false;
  }
  const gp_Ax3 anOld = anAsk.Cylinder->Position();
  const gp_Dir anA   = anOld.Direction();
  for (const int aS : {1, 2})
  {
    const occ::handle<Geom2d_Line> aLine =
      occ::down_cast<Geom2d_Line>(theSD->Interference(aS).PCurveOnSurf());
    if (aLine.IsNull())
    {
      return false;
    }
    anAsk.Us[aS]       = aLine->Lin2d().Location().X();
    anAsk.Contacts[aS] = ElSLib::CylinderValue(anAsk.Us[aS], 0.0, anOld, anAsk.Cylinder->Radius());
  }
  // a concave edge rolls from the air, the bounds of its faces turned; a mixed lean is no roll
  if (ChFi3d_LeanOf(anAsk.Contacts, anOld.Location(), anAsk.Outs) == ChFi3d_Lean::Mixed)
  {
    return false;
  }
  // the contact line of a side carried to the start, the middle and the end of the spine
  const auto aStands = [&](const int theS) {
    const int anOff =
      ChFi3d_ContactOffAt(theTools, anAsk.Faces[theS], anAsk.Contacts[theS], aSpine, anA);
    return anOff == 0 ? ChFi3d_ContactStands::On
                      : (anOff == 3 ? ChFi3d_ContactStands::Off : ChFi3d_ContactStands::Partly);
  };
  const ChFi3d_ContactStands aFirst  = aStands(1);
  const ChFi3d_ContactStands aSecond = aStands(2);
  if (aFirst == ChFi3d_ContactStands::Partly || aSecond == ChFi3d_ContactStands::Partly
      || (aFirst == ChFi3d_ContactStands::On && aSecond == ChFi3d_ContactStands::On))
  {
    return false;
  }
  if (aFirst == ChFi3d_ContactStands::On)
  {
    return ChFi3d_RollOneSide(theDS, theEFMap, theSD, anAsk, 2);
  }
  if (aSecond == ChFi3d_ContactStands::On)
  {
    return ChFi3d_RollOneSide(theDS, theEFMap, theSD, anAsk, 1);
  }
  // both off their faces: a roll on one far edge where the other face still holds the contact,
  // else through both
  return ChFi3d_RollOneSide(theDS, theEFMap, theSD, anAsk, 1)
         || ChFi3d_RollOneSide(theDS, theEFMap, theSD, anAsk, 2)
         || ChFi3d_RollBothSides(theDS, theEFMap, theSD, anAsk);
}

//=================================================================================================

static bool ChFi3d_CutOnFaceBeyond(TopOpeBRepDS_DataStructure&         theDS,
                                   const ChFiDS_Map&                   theEFMap,
                                   const occ::handle<ChFiDS_SurfData>& theSD,
                                   const TopoDS_Face&                  theF1,
                                   const TopoDS_Face&                  theF2,
                                   const TopoDS_Edge&                  theSpineEdge,
                                   ChFi3d_FaceTools&                   theTools,
                                   ChFi3d_CutSides&                    theCut)
{
  const occ::handle<Geom_CylindricalSurface> aCyl =
    occ::down_cast<Geom_CylindricalSurface>(theDS.Surface(theSD->Surf()).Surface());
  TopoDS_Face       aFaces[3] = {TopoDS_Face(), theF1, theF2};
  gp_Dir            anOuts[3];
  BRepAdaptor_Curve aSpine(theSpineEdge);
  if (aCyl.IsNull() || aSpine.GetType() != GeomAbs_Line || !ChFi3d_PlaneNormal(theF1, anOuts[1])
      || !ChFi3d_PlaneNormal(theF2, anOuts[2]))
  {
    return false;
  }
  const double aR    = aCyl->Radius();
  const gp_Ax3 anOld = aCyl->Position();
  const gp_Dir anA   = anOld.Direction();
  const gp_Pnt aC0   = anOld.Location();
  double       aUs[3];
  gp_Pnt       aContacts[3];
  for (const int aS : {1, 2})
  {
    const occ::handle<Geom2d_Line> aLine =
      occ::down_cast<Geom2d_Line>(theSD->Interference(aS).PCurveOnSurf());
    if (aLine.IsNull())
    {
      return false;
    }
    aUs[aS]       = aLine->Lin2d().Location().X();
    aContacts[aS] = ElSLib::CylinderValue(aUs[aS], 0.0, anOld, aR);
  }
  // a concave edge fills from the air, the bounds of its faces turned; a mixed lean is no such cut
  const ChFi3d_Lean aLean = ChFi3d_LeanOf(aContacts, aC0, anOuts);
  if (aLean == ChFi3d_Lean::Mixed)
  {
    return false;
  }
  const bool isConcave = aLean == ChFi3d_Lean::Concave;
  // the side whose contact line lies off its face at the start, the middle and the end of the spine
  const auto anOffs = [&](const int theS) {
    return ChFi3d_ContactOffAt(theTools, aFaces[theS], aContacts[theS], aSpine, anA);
  };
  const int anOff1 = anOffs(1), anOff2 = anOffs(2);
  // the sides cut: a contact off its face along the whole spine; one off in part is no such cut
  bool isCut[3] = {false, false, false};
  for (const int aS : {1, 2})
  {
    const int anOff = aS == 1 ? anOff1 : anOff2;
    if (anOff != 0 && anOff != 3)
    {
      return false;
    }
    isCut[aS] = anOff == 3;
  }
  if (!isCut[1] && !isCut[2])
  {
    return false;
  }

  //! The face beyond the far edge of a side cut and where the section crosses it.
  struct Crossing
  {
    TopoDS_Face B;
    gp_Dir      BOut;
    gp_Pnt      At;
  };
  // the walk over the far edge of side theT, the section read from the contact of the other side
  // (on its face, or off it and cut too): the first face beyond whose plane the arc crosses inside
  // it
  const auto crossingOf = [&](const int theT) {
    const int   aFrom = 3 - theT;
    Crossing    aFound;
    TopoDS_Edge anE;
    gp_Pnt      anE0;
    if (!ChFi3d_FarEdgeOf(aFaces[theT], theSpineEdge, anA, aContacts[theT], aC0, anE, anE0)
        || aSpine.Line().Distance(anE0)
             >= aSpine.Line().Distance(aContacts[theT]) - Precision::Confusion())
    {
      return aFound;
    }
    // the section circle about C0 in the frame whose u = 0 is the contact of the other side
    gp_Ax3 aFrame(aC0, anA, gp_Dir(gp_Vec(aC0, aContacts[aFrom])));
    double aUT = 0.0, aVT = 0.0;
    ElSLib::CylinderParameters(aFrame, aR, aContacts[theT], aUT, aVT);
    if (aUT > M_PI)
    {
      aFrame.YReverse();
      ElSLib::CylinderParameters(aFrame, aR, aContacts[theT], aUT, aVT);
    }
    // the faces beyond, one far edge after another: the first whose plane the arc crosses inside it
    TopoDS_Face   aB;
    gp_Dir        aBOut;
    gp_Pnt        aCrossAt;
    TopoDS_Face   aCur      = aFaces[theT];
    TopoDS_Edge   aCurE     = anE;
    constexpr int aMaxSteps = 4;
    for (int aStep = 0; aStep < aMaxSteps && aB.IsNull(); ++aStep)
    {
      const TopoDS_Face aNext = ChFi3d_OtherFace(theEFMap, aCurE, aCur);
      gp_Dir            aNextOut;
      if (aNext.IsNull() || !ChFi3d_PlaneNormal(aNext, aNextOut)
          || std::abs(gp_Vec(aNextOut).Dot(gp_Vec(anA))) > Precision::Angular())
      {
        return aFound;
      }
      // the circle crosses the plane where d(C0) + R (cos u X.n + sin u Y.n) = 0; the first from F
      const gp_Pln aPlane(BRepAdaptor_Surface(aNext).Plane());
      const double aD0    = gp_Vec(aPlane.Location(), aC0).Dot(gp_Vec(aNextOut));
      const double aXn    = gp_Vec(aFrame.XDirection()).Dot(gp_Vec(aNextOut));
      const double aYn    = gp_Vec(aFrame.YDirection()).Dot(gp_Vec(aNextOut));
      const double anAmp  = std::hypot(aXn, aYn);
      double       aCross = RealLast();
      if (anAmp * aR >= std::abs(aD0))
      {
        const double aPhi   = std::atan2(aYn, aXn);
        const double anAcos = std::acos(-aD0 / (aR * anAmp));
        for (const double aU0 : {aPhi + anAcos, aPhi - anAcos})
        {
          double aU = aU0;
          while (aU < 0.0)
          {
            aU += 2.0 * M_PI;
          }
          while (aU >= 2.0 * M_PI)
          {
            aU -= 2.0 * M_PI;
          }
          if (aU > Precision::Angular() && aU < aUT - Precision::Angular())
          {
            aCross = std::min(aCross, aU);
          }
        }
      }
      if (aCross != RealLast())
      {
        // crossed inside the face beyond at the start, the middle and the end of the spine: a face
        // beyond ending part way along it (the bottom of a pocket) is no cut
        const gp_Pnt anAt = ElSLib::CylinderValue(aCross, 0.0, aFrame, aR);
        if (ChFi3d_ContactOffAt(theTools, aNext, anAt, aSpine, anA) == 0)
        {
          aB       = aNext;
          aBOut    = aNextOut;
          aCrossAt = anAt;
          break;
        }
      }
      // not crossed inside it: that face is eaten too, the walk goes on over its other edge along
      // the spine; the fill of a concave edge covers its face and no face past the one beyond:
      // crossed outside it, the fill would grow material over it, which is no cut
      if (isConcave)
      {
        return aFound;
      }
      TopoDS_Edge anOther;
      int         aCount = 0;
      for (TopExp_Explorer anExp(aNext, TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
        if (anEdge.IsSame(aCurE))
        {
          continue;
        }
        BRepAdaptor_Curve aCurve(anEdge);
        if (aCurve.GetType() == GeomAbs_Line
            && aCurve.Line().Direction().IsParallel(anA, Precision::Angular()))
        {
          anOther = anEdge;
          ++aCount;
        }
      }
      if (aCount != 1)
      {
        return aFound;
      }
      aCur  = aNext;
      aCurE = anOther;
    }
    if (aB.IsNull())
    {
      return aFound;
    }
    aFound.B    = aB;
    aFound.BOut = aBOut;
    aFound.At   = aCrossAt;
    return aFound;
  };
  Crossing aCrossings[3];
  for (const int aS : {1, 2})
  {
    if (isCut[aS])
    {
      aCrossings[aS] = crossingOf(aS);
      if (aCrossings[aS].B.IsNull())
      {
        return false;
      }
    }
  }
  // the arc between the sides stays behind the planes of both faces and of every face cut: each
  // face beyond keeps the side its face runs from
  std::vector<ChFi3d_Bound> aBounds = {ChFi3d_Bound{aContacts[1], anOuts[1]},
                                       ChFi3d_Bound{aContacts[2], anOuts[2]}};
  gp_Pnt                    aSidesAt[3] = {gp_Pnt(), aContacts[1], aContacts[2]};
  for (const int aS : {1, 2})
  {
    if (!isCut[aS])
    {
      continue;
    }
    gp_Dir aBKeep = aCrossings[aS].BOut;
    if (gp_Vec(aCrossings[aS].At, aContacts[3 - aS]).Dot(gp_Vec(aBKeep)) > 0.0)
    {
      aBKeep.Reverse();
    }
    aBounds.push_back(ChFi3d_Bound{aCrossings[aS].At, aBKeep});
    aSidesAt[aS] = aCrossings[aS].At;
  }
  // KPart frame: side 1 at u = 0, side 2 at u in (0, pi)
  gp_Ax3 aNew(aC0, anA, gp_Dir(gp_Vec(aC0, aSidesAt[1])));
  double aU2 = 0.0, aV2 = 0.0;
  ElSLib::CylinderParameters(aNew, aR, aSidesAt[2], aU2, aV2);
  if (aU2 > M_PI)
  {
    aNew.YReverse();
    ElSLib::CylinderParameters(aNew, aR, aSidesAt[2], aU2, aV2);
  }
  if (!ChFi3d_ArcWithin(aNew, aR, aU2, aBounds))
  {
    return false;
  }
  const double aUOf[3] = {0.0, 0.0, aU2};
  ChFi3d_LayRoll(theDS, theSD, aCyl, aUs[1], new Geom_CylindricalSurface(aNew, aR), 0.0);
  for (const int aS : {1, 2})
  {
    if (!isCut[aS])
    {
      ChFi3d_LaySideOnLine(theDS, theSD, aS, aFaces[aS], aContacts[aS], anA, aUOf[aS]);
      continue;
    }
    const Crossing& aCrossing = aCrossings[aS];
    ChFi3d_LaySideOnLine(theDS, theSD, aS, aCrossing.B, aCrossing.At, anA, aUOf[aS]);
    // the transition on B: the part of B taken off (convex) or covered (concave) lies from the
    // crossing away from the foot of the axis
    ChFiDS_FaceInterference& anFI = theSD->ChangeInterference(aS);
    anFI.SetTransition(ChFi3d_KeptTransition(aCrossing.B,
                                             theDS.Curve(anFI.LineIndex()).Curve(),
                                             anFI.PCurveOnFace(),
                                             0.0,
                                             gp_Vec(aC0, aCrossing.At)));
    if (aS == 1)
    {
      theSD->ChangeIndexOfS1(theDS.AddShape(aCrossing.B));
      theSD->SetIndexOfC1(0);
    }
    else
    {
      theSD->ChangeIndexOfS2(theDS.AddShape(aCrossing.B));
      theSD->SetIndexOfC2(0);
    }
    theCut.Beyond[aS] = aCrossing.B;
  }
  return true;
}
