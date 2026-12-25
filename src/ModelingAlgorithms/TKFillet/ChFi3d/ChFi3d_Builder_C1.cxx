// Created on: 1994-03-09
// Created by: Isabelle GRIGNON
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

//  Modified by skv - Mon Jun  7 18:38:57 2004 OCC5898
//  Modified by skv - Thu Aug 21 11:55:58 2008 OCC20222

#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <Adaptor2d_Curve2d.hxx>
#include <Blend_FuncInv.hxx>
#include <BRepAlgo_NormalProjection.hxx>
#include <BRepBlend_Line.hxx>
#include <BRepExtrema_ExtCC.hxx>
#include <BRepLib_MakeEdge.hxx>
#include <BRepTools.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <BRepTopAdaptor_TopolTool.hxx>
#include <ChFi3d.hxx>
#include <ChFi3d_Builder.hxx>
#include <ChFi3d_Builder_0.hxx>
#include <ChFiDS_CommonPoint.hxx>
#include <ChFiDS_FaceInterference.hxx>
#include <ChFiDS_SurfData.hxx>
#include <NCollection_Sequence.hxx>
#include <NCollection_HSequence.hxx>
#include <ChFiDS_Stripe.hxx>
#include <NCollection_List.hxx>
#include <ChFiDS_Map.hxx>
#include <ChFiDS_Spine.hxx>
#include <ElCLib.hxx>
#include <Extrema_ExtCC.hxx>
#include <Extrema_ExtPC.hxx>
#include <Extrema_ExtPS.hxx>
#include <Extrema_ExtCS.hxx>
#include <Extrema_LocateExtCC.hxx>
#include <Extrema_POnCurv.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2dInt_GInter.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_BoundedCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Curve.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_Surface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <GeomAbs_Shape.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <GeomInt_IntSS.hxx>
#include <GeomLib.hxx>
#include <GeomProjLib.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec2d.hxx>
#include <IntCurveSurface_HInter.hxx>
#include <IntCurveSurface_IntersectionPoint.hxx>
#include <IntRes2d_IntersectionPoint.hxx>
#include <Precision.hxx>
#include <Standard_ConstructionError.hxx>
#include <Standard_Failure.hxx>
#include <Standard_NotImplemented.hxx>
#include <StdFail_NotDone.hxx>
#include <NCollection_Array1.hxx>
#include <TopAbs.hxx>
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
#include <TopOpeBRepDS_Curve.hxx>
#include <TopOpeBRepDS_CurvePointInterference.hxx>
#include <TopOpeBRepDS_DataStructure.hxx>
#include <TopOpeBRepDS_HDataStructure.hxx>
#include <TopOpeBRepDS_Kind.hxx>
#include <TopOpeBRepDS_Interference.hxx>
#include <TopOpeBRepDS_Point.hxx>
#include <TopOpeBRepDS_SolidSurfaceInterference.hxx>
#include <TopOpeBRepDS_Surface.hxx>
#include <TopOpeBRepDS_SurfaceCurveInterference.hxx>
#include <TopOpeBRepDS_Transition.hxx>

#ifdef OCCT_DEBUG
//  Modified by Sergey KHROMOV - Thu Apr 11 12:23:40 2002 Begin
// The method
// ChFi3d_Builder::PerformMoreSurfdata(const int Index)
// is totally rewroted.
//  Modified by Sergey KHROMOV - Thu Apr 11 12:23:40 2002 End

extern double t_same, t_inter, t_sameinter;
extern void   ChFi3d_InitChron(OSD_Chronometer& ch);
extern void   ChFi3d_ResultChron(OSD_Chronometer& ch, double& time);
#endif
#include <Geom2dAPI_ProjectPointOnCurve.hxx>
#include <math_FunctionSample.hxx>
#include <IntRes2d_IntersectionSegment.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_BoundedSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>

static double recadre(const double p,
                      const double ref,
                      const bool   isfirst,
                      const double first,
                      const double last)
{
  double pp = p;
  if (isfirst)
  {
    pp -= (last - first);
  }
  else
  {
    pp += (last - first);
  }
  if (std::abs(pp - ref) < std::abs(p - ref))
  {
    return pp;
  }
  return p;
}

//=======================================================================
// function : Update
// purpose  : Calculate the intersection of the face at the end of
//           the tangency line to update CommonPoint and its
//           parameter in FaceInterference.
//=======================================================================

static bool Update(const occ::handle<Adaptor3d_Surface>& fb,
                   const occ::handle<Adaptor2d_Curve2d>& pcfb,
                   const occ::handle<Adaptor3d_Surface>& surf,
                   ChFiDS_FaceInterference&              fi,
                   ChFiDS_CommonPoint&                   cp,
                   gp_Pnt2d&                             p2dbout,
                   const bool                            isfirst,
                   double&                               pared,
                   double&                               wop,
                   const double                          tol)
{
  Adaptor3d_CurveOnSurface         c1(pcfb, fb);
  occ::handle<Geom2d_Curve>        pc  = fi.PCurveOnSurf();
  occ::handle<Geom2dAdaptor_Curve> hpc = new Geom2dAdaptor_Curve(pc);
  Adaptor3d_CurveOnSurface         c2(hpc, surf);
  Extrema_LocateExtCC              ext(c1, c2, pared, wop);
  if (ext.IsDone())
  {
    double dist2 = ext.SquareDistance();
    if (dist2 < tol * tol)
    {
      Extrema_POnCurv ponc1, ponc2;
      ext.Point(ponc1, ponc2);
      double parfb = ponc1.Parameter();
      p2dbout      = pcfb->Value(parfb);
      pared        = ponc1.Parameter();
      wop          = ponc2.Parameter();
      fi.SetParameter(wop, isfirst);
      cp.Reset();
      cp.SetPoint(ponc1.Value());
      return true;
    }
  }
  return false;
}

//=======================================================================
// function : TouchAtEnd
// purpose  : where the line of contact of a stripe end only touches the face at end, the point of
//            touching nearest the end of the stripe, within half its range: the intersection
//            finds a meeting at one point or not by the rounding of its walk. A rounding of the
//            root of a boss on the round corner of a plate: the line of contact a circle on the
//            wall of the boss, the flat side the root runs on into tangent to that wall. Taken
//            where the two stand within the tolerance of a point; tried after the meeting and the
//            extrema along an edge of tangency, so it decides only an end that had no cap.
//=======================================================================

static bool TouchAtEnd(const occ::handle<Adaptor3d_Surface>& fb,
                       const occ::handle<Adaptor3d_Curve>&   ct,
                       ChFiDS_FaceInterference&              fi,
                       ChFiDS_CommonPoint&                   cp,
                       gp_Pnt2d&                             p2dbout,
                       const bool                            isfirst,
                       double&                               wop)
{
  const double  uf = ct->FirstParameter(), ul = ct->LastParameter();
  Extrema_ExtCS anExt(*ct, *fb, Precision::PConfusion(), Precision::PConfusion());
  if (!anExt.IsDone() || anExt.IsParallel())
  {
    return false;
  }
  bool            aFound = false;
  double          aDist = 0.5 * (ul - uf), aW = 0.;
  Extrema_POnSurf aBest;
  for (int i = 1; i <= anExt.NbExt(); i++)
  {
    if (anExt.SquareDistance(i) > Precision::SquareConfusion())
    {
      continue;
    }
    Extrema_POnCurv anOnC;
    Extrema_POnSurf anOnS;
    anExt.Points(i, anOnC, anOnS);
    const double w =
      ct->IsPeriodic() ? recadre(anOnC.Parameter(), wop, isfirst, uf, ul) : anOnC.Parameter();
    if (std::abs(w - wop) < aDist)
    {
      aFound = true;
      aDist  = std::abs(w - wop);
      aW     = w;
      aBest  = anOnS;
    }
  }
  if (!aFound)
  {
    return false;
  }
  double u, v;
  aBest.Parameter(u, v);
  p2dbout.SetCoord(u, v);
  fi.SetParameter(aW, isfirst);
  cp.Reset();
  cp.SetPoint(ct->Value(aW));
  wop = aW;
  return true;
}

//=======================================================================
// function : Update
// purpose  : Intersect surface <fb> and 3d curve <ct>
//           Update <isfirst> parameter of FaceInterference <fi> and point of
//           CommonPoint <cp>. Return new intersection parameters in <wop>
//           and <p2dbout>
//=======================================================================

static bool Update(const occ::handle<Adaptor3d_Surface>& fb,
                   const occ::handle<Adaptor3d_Curve>&   ct,
                   ChFiDS_FaceInterference&              fi,
                   ChFiDS_CommonPoint&                   cp,
                   gp_Pnt2d&                             p2dbout,
                   const bool                            isfirst,
                   double&                               wop)
{
  IntCurveSurface_HInter Intersection;
  // check if in KPart the limits of the tangency line
  // are already in place at this stage.
  // Modif lvt : the periodic cases are reframed, espercially if nothing was found.
  double w, uf = ct->FirstParameter(), ul = ct->LastParameter();

  double wbis = 0.;

  bool isperiodic = ct->IsPeriodic(), recadrebis = false;
  Intersection.Perform(ct, fb);
  if (Intersection.IsDone())
  {
    int    nbp = Intersection.NbPoints(), i, isol = 0, isolbis = 0;
    double dist    = Precision::Infinite();
    double distbis = Precision::Infinite();
    for (i = 1; i <= nbp; i++)
    {
      w = Intersection.Point(i).W();
      if (isperiodic)
      {
        w = recadre(w, wop, isfirst, uf, ul);
      }
      if (uf <= w && ul >= w && std::abs(w - wop) < dist)
      {
        isol = i;
        dist = std::abs(w - wop);
      }
    }
    if (isperiodic)
    {
      for (i = 1; i <= nbp; i++)
      {
        w = Intersection.Point(i).W();
        if (uf <= w && ul >= w && std::abs(w - wop) < distbis
            && (std::abs(w - ul) <= 0.01 || std::abs(w - uf) <= 0.01))
        {
          isolbis    = i;
          wbis       = recadre(w, wop, isfirst, uf, ul);
          distbis    = std::abs(wbis - wop);
          recadrebis = true;
        }
      }
    }
    if (isol == 0 && isolbis == 0)
    {
      // ON A PERIODIC CURVE A MEETING PAST THE END OF THE PERIOD IS THE SAME POINT: the line of contact of a rounding
      // along the root of a boss R5, a whole circle, meets the extension of the flat side at the last end of the stripe
      // at 0.4636, which brought next to the end of the stripe (5.97) is 6.746 - past 2 pi, refused as off the curve,
      // and the end was left with no cap. The meeting nearest the end of the stripe, within half a period of it, is
      // taken with its parameter as brought there.
      if (!isperiodic)
      {
        return false;
      }
      const double half = 0.5 * (ul - uf);
      for (i = 1; i <= nbp; i++)
      {
        w = recadre(Intersection.Point(i).W(), wop, isfirst, uf, ul);
        if (std::abs(w - wop) < std::min(dist, half))
        {
          isol = i;
          dist = std::abs(w - wop);
          wbis = w;
        }
      }
      if (isol == 0)
      {
        return false;
      }
      IntCurveSurface_IntersectionPoint pint = Intersection.Point(isol);
      p2dbout.SetCoord(pint.U(), pint.V());
      fi.SetParameter(wbis, isfirst);
      cp.Reset();
      cp.SetPoint(ct->Value(wbis));
      wop = wbis;
      return true;
    }
    if (!recadrebis)
    {
      IntCurveSurface_IntersectionPoint pint = Intersection.Point(isol);
      p2dbout.SetCoord(pint.U(), pint.V());
      w = pint.W();
      if (isperiodic)
      {
        w = ElCLib::InPeriod(w, uf, ul);
      }
    }
    else
    {
      if (dist > distbis)
      {
        IntCurveSurface_IntersectionPoint pint = Intersection.Point(isolbis);
        p2dbout.SetCoord(pint.U(), pint.V());
        w = wbis;
      }
      else
      {
        IntCurveSurface_IntersectionPoint pint = Intersection.Point(isol);
        p2dbout.SetCoord(pint.U(), pint.V());
        w = pint.W();
        w = ElCLib::InPeriod(w, uf, ul);
      }
    }
    fi.SetParameter(w, isfirst);
    cp.Reset();
    cp.SetPoint(ct->Value(w));
    wop = w;
    return true;
  }
  return false;
}

//=================================================================================================

//! The part of the line of contact <theLine> of <theFi> an end of its stripe is looked for on: the
//! whole of a closed line, the piece of an open one.
static occ::handle<GeomAdaptor_Curve> ChFi3d_ContactToMeet(const occ::handle<Geom_Curve>& theLine,
                                                           const ChFiDS_FaceInterference& theFi)
{
  return theLine->IsPeriodic()
           ? new GeomAdaptor_Curve(theLine)
           : new GeomAdaptor_Curve(theLine, theFi.FirstParameter(), theFi.LastParameter());
}

//=======================================================================
// function : IntersUpdateOnSame
// purpose  : Intersect  curve <c3dFI> of ChFi-<Fop> interference with extended
//           surface <HBs> of <Fprol> . Return intersection parameters in
//           <FprolUV>, <c3dU> and updating <FIop> and <CPop>
//           <HGs> is a surface of ChFi
//           <Fop> is a face having 2 edges at corner with OnSame state
//           <Fprol> is a face non-adjacent to spine edge
//           <Vtx> is a corner vertex
//=======================================================================

static bool IntersUpdateOnSame(occ::handle<GeomAdaptor_Surface>& HGs,
                               occ::handle<BRepAdaptor_Surface>& HBs,
                               const occ::handle<Geom_Curve>&    c3dFI,
                               const TopoDS_Face&                Fop,
                               const TopoDS_Face&                Fprol,
                               const TopoDS_Edge&                Eprol,
                               const TopoDS_Vertex&              Vtx,
                               const bool                        isFirst,
                               const double                      Tol,
                               ChFiDS_FaceInterference&          FIop,
                               ChFiDS_CommonPoint&               CPop,
                               gp_Pnt2d&                         FprolUV,
                               double&                           c3dU)
{
  // add more or less restrictive criterions to
  // decide if the intersection is done with the face at
  // extended end or if the end is sharp.
  double                               uf    = FIop.FirstParameter();
  double                               ul    = FIop.LastParameter();
  const occ::handle<GeomAdaptor_Curve> Hc3df = ChFi3d_ContactToMeet(c3dFI, FIop);

  const bool   isTangent = ChFi3d::IsTangentFaces(Eprol, Fprol, Fop);
  const double anEnd     = c3dU;
  bool         isMet     = Update(HBs, Hc3df, FIop, CPop, FprolUV, isFirst, c3dU);
  if (!isMet && isTangent)
  {
    occ::handle<Geom2d_Curve> gpcprol = BRep_Tool::CurveOnSurface(Eprol, Fprol, uf, ul);
    if (gpcprol.IsNull())
    {
      throw Standard_ConstructionError("Failed to get p-curve of edge");
    }
    occ::handle<Geom2dAdaptor_Curve> pcprol  = new Geom2dAdaptor_Curve(gpcprol);
    double                           partemp = BRep_Tool::Parameter(Vtx, Eprol);
    isMet = Update(HBs, pcprol, HGs, FIop, CPop, FprolUV, isFirst, partemp, c3dU, Tol);
  }
  if (!isMet)
  {
    return TouchAtEnd(HBs, Hc3df, FIop, CPop, FprolUV, isFirst, c3dU);
  }
  if (!isTangent || !c3dFI->IsPeriodic())
  {
    return true;
  }
  // a circle on a plane touches a cylinder tangent to that plane at two points, and either meeting
  // above gives one of them by the rounding of its walk: the touch nearer the end of the stripe is
  // taken. An arc R10 rounded R2.1 past the rounding R2 of the edge before it: the meeting found
  // stands at 1.913 of the circle, the end of the stripe at 0.254. The meeting may be given in the
  // period of the circle and the touch next to the end, a turn apart: they are measured round the
  // circle, and one point met twice stays as it was met
  ChFiDS_FaceInterference aTouchFI = FIop;
  ChFiDS_CommonPoint      aTouchCP = CPop;
  gp_Pnt2d                aTouchUV;
  double                  aTouchU = anEnd;
  const auto              aGap    = [&](const double theU) {
    return std::abs(std::remainder(theU - anEnd, c3dFI->Period()));
  };
  if (TouchAtEnd(HBs, Hc3df, aTouchFI, aTouchCP, aTouchUV, isFirst, aTouchU)
      && aTouchCP.Point().Distance(CPop.Point()) > Tol && aGap(aTouchU) < aGap(c3dU))
  {
    FIop    = aTouchFI;
    CPop    = aTouchCP;
    FprolUV = aTouchUV;
    c3dU    = aTouchU;
  }
  return true;
}

//=======================================================================
// function : Update
// purpose  : Calculate the extrema curveonsurf/curveonsurf to prefer
//           the values concerning the trace on surf and the pcurve on the
//           face at end.
//=======================================================================

static bool Update(const occ::handle<Adaptor3d_Surface>& face,
                   const occ::handle<Adaptor2d_Curve2d>& edonface,
                   const occ::handle<Adaptor3d_Surface>& surf,
                   ChFiDS_FaceInterference&              fi,
                   ChFiDS_CommonPoint&                   cp,
                   const bool                            isfirst)
{
  if (!cp.IsOnArc())
  {
    return false;
  }
  Adaptor3d_CurveOnSurface  c1(edonface, face);
  double                    pared      = cp.ParameterOnArc();
  double                    parltg     = fi.Parameter(isfirst);
  occ::handle<Geom2d_Curve> pc         = fi.PCurveOnSurf();
  double                    f          = fi.FirstParameter();
  double                    l          = fi.LastParameter();
  double                    delta      = 0.1 * (l - f);
  f                                    = std::max(f - delta, pc->FirstParameter());
  l                                    = std::min(l + delta, pc->LastParameter());
  occ::handle<Geom2dAdaptor_Curve> hpc = new Geom2dAdaptor_Curve(pc, f, l);
  Adaptor3d_CurveOnSurface         c2(hpc, surf);

  Extrema_LocateExtCC ext(c1, c2, pared, parltg);
  if (ext.IsDone())
  {
    Extrema_POnCurv ponc1, ponc2;
    ext.Point(ponc1, ponc2);
    pared  = ponc1.Parameter();
    parltg = ponc2.Parameter();
    if ((parltg > f) && (parltg < l))
    {
      ////modified by jgv, 10.05.2012 for the bug 23139, 25657////
      occ::handle<Geom2d_Curve> PConF = fi.PCurveOnFace();
      if (!PConF.IsNull())
      {
        occ::handle<Geom2d_TrimmedCurve> aTrCurve = occ::down_cast<Geom2d_TrimmedCurve>(PConF);
        if (!aTrCurve.IsNull())
        {
          PConF = aTrCurve->BasisCurve();
        }
        if (!PConF->IsPeriodic())
        {
          if (isfirst)
          {
            double fpar = PConF->FirstParameter();
            if (parltg < fpar)
            {
              parltg = fpar;
            }
          }
          else
          {
            double lpar = PConF->LastParameter();
            if (parltg > lpar)
            {
              parltg = lpar;
            }
          }
        }
      }
      /////////////////////////////////////////////////////
      fi.SetParameter(parltg, isfirst);
      cp.SetArc(cp.Tolerance(), cp.Arc(), pared, cp.TransitionOnArc());
      return true;
    }
  }
  return false;
}

//=================================================================================================

static void ChFi3d_ExtendSurface(occ::handle<Geom_Surface>& S, int& prol)
{
  if (prol)
  {
    return;
  }

  prol = (S->IsKind(STANDARD_TYPE(Geom_BSplineSurface))  ? 1
          : S->IsKind(STANDARD_TYPE(Geom_BezierSurface)) ? 2
                                                         : 0);
  if (!prol)
  {
    return;
  }

  double length, umin, umax, vmin, vmax;
  gp_Pnt P1, P2;
  S->Bounds(umin, umax, vmin, vmax);
  S->D0(umin, vmin, P1);
  S->D0(umax, vmax, P2);
  length = P1.Distance(P2);

  occ::handle<Geom_BoundedSurface> aBS = occ::down_cast<Geom_BoundedSurface>(S);
  GeomLib::ExtendSurfByLength(aBS, length, 1, false, true);
  GeomLib::ExtendSurfByLength(aBS, length, 1, true, true);
  GeomLib::ExtendSurfByLength(aBS, length, 1, false, false);
  GeomLib::ExtendSurfByLength(aBS, length, 1, true, false);
  S = aBS;
}

//=======================================================================
// function : ComputeCurve2d
// purpose  : calculate the 2d of the curve Ct on face Face
//=======================================================================

static void ComputeCurve2d(const occ::handle<Geom_Curve>& Ct,
                           TopoDS_Face&                   Face,
                           occ::handle<Geom2d_Curve>&     C2d)
{
  TopoDS_Edge                                                   E1;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapE1;
  BRepLib_MakeEdge                                              Bedge(Ct);
  TopoDS_Edge                                                   edg = Bedge.Edge();
  BRepAlgo_NormalProjection                                     OrtProj;
  OrtProj.Init(Face);
  OrtProj.Add(edg);
  OrtProj.SetParams(1.e-6, 1.e-6, GeomAbs_C1, 14, 16);
  OrtProj.SetLimit(false);
  OrtProj.Compute3d(false);
  OrtProj.Build();
  double up1, up2;
  if (OrtProj.IsDone())
  {
    TopExp::MapShapes(OrtProj.Projection(), TopAbs_EDGE, MapE1);
    if (MapE1.Extent() != 0)
    {
      TopoDS_Shape aLocalShape = TopoDS_Shape(MapE1(1));
      E1                       = TopoDS::Edge(aLocalShape);
      //      E1=TopoDS::Edge( TopoDS_Shape (MapE1(1)));
      C2d = BRep_Tool::CurveOnSurface(E1, Face, up1, up2);
    }
  }
}

//=================================================================================================

//! THE PARAMETER OF THE POINT OF theCurve NEAREST theP: the search of extrema gives the farthest
//! point too, in no order - on an arc of R25 prolonged, the farthest of a vertex lying on it stands
//! 25.3 mm away and the nearest 7.6e-15. Raises where the search finds none.
static double ChFi3d_NearestParameter(const gp_Pnt& theP, const Adaptor3d_Curve& theCurve, const double theTol)
{
  Extrema_ExtPC anExt(theP, theCurve, theTol);
  if (!anExt.IsDone() || anExt.NbExt() == 0)
  {
    throw Standard_Failure("the end of a blend is on no point of the edge it runs past");
  }
  int aNearest = 1;
  for (int i = 2; i <= anExt.NbExt(); ++i)
  {
    if (anExt.SquareDistance(i) < anExt.SquareDistance(aNearest))
    {
      aNearest = i;
    }
  }
  return anExt.Point(aNearest).Parameter();
}

//=================================================================================================

static void ChFi3d_Recale(const BRepAdaptor_Surface& Bs,
                          gp_Pnt2d&                  p1,
                          gp_Pnt2d&                  p2,
                          const bool                 refon1)
{
  occ::handle<Geom_Surface>                   surf = Bs.GeomSurfaceOriginal();
  occ::handle<Geom_RectangularTrimmedSurface> ts =
    occ::down_cast<Geom_RectangularTrimmedSurface>(surf);
  if (!ts.IsNull())
  {
    surf = ts->BasisSurface();
  }
  if (surf->IsUPeriodic())
  {
    double u1 = p1.X(), u2 = p2.X();
    double uper = surf->UPeriod();
    if (fabs(u2 - u1) > 0.5 * uper)
    {
      if (u2 < u1 && refon1)
      {
        u2 += uper;
      }
      else if (u2 < u1 && !refon1)
      {
        u1 -= uper;
      }
      else if (u1 < u2 && refon1)
      {
        u2 -= uper;
      }
      else if (u1 < u2 && !refon1)
      {
        u1 += uper;
      }
    }
    p1.SetX(u1);
    p2.SetX(u2);
  }
  if (surf->IsVPeriodic())
  {
    double v1 = p1.Y(), v2 = p2.Y();
    double vper = surf->VPeriod();
    if (fabs(v2 - v1) > 0.5 * vper)
    {
      if (v2 < v1 && refon1)
      {
        v2 += vper;
      }
      else if (v2 < v1 && !refon1)
      {
        v1 -= vper;
      }
      else if (v1 < v2 && refon1)
      {
        v2 -= vper;
      }
      else if (v1 < v2 && !refon1)
      {
        v1 += vper;
      }
    }
    p1.SetY(v1);
    p2.SetY(v2);
  }
}

//=======================================================================
// function : ChFi3d_SelectStripe
// purpose  : find stripe with ChFiDS_OnSame state if <thePrepareOnSame> is True
//=======================================================================

bool ChFi3d_SelectStripe(NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator& It,
                         const TopoDS_Vertex&                                    Vtx,
                         const bool                                              thePrepareOnSame)
{
  if (!thePrepareOnSame)
  {
    return true;
  }

  for (; It.More(); It.Next())
  {
    int                        sens   = 0;
    occ::handle<ChFiDS_Stripe> stripe = It.Value();
    ChFi3d_IndexOfSurfData(Vtx, stripe, sens);
    ChFiDS_State stat;
    if (sens == 1)
    {
      stat = stripe->Spine()->FirstStatus();
    }
    else
    {
      stat = stripe->Spine()->LastStatus();
    }
    if (stat == ChFiDS_OnSame)
    {
      return true;
    }
  }

  return false;
}

//=================================================================================================

//! Whether the curve <theCurve> runs along the edge <theEdge> from its vertex <theVertex> and ends
//! inside it. <theEnd> is the parameter on the edge where it ends.
static bool ChFi3d_LiesOnEdgeFrom(const occ::handle<Geom_Curve>& theCurve,
                                  const TopoDS_Edge&             theEdge,
                                  const TopoDS_Vertex&           theVertex,
                                  const double                   theTol,
                                  double&                        theEnd)
{
  const TopoDS_Vertex aFirstV = TopExp::FirstVertex(theEdge);
  const TopoDS_Vertex aLastV  = TopExp::LastVertex(theEdge);
  if (aFirstV.IsSame(aLastV) || (!aFirstV.IsSame(theVertex) && !aLastV.IsSame(theVertex)))
  {
    return false;
  }
  double                        aFirst = 0.0, aLast = 0.0;
  const occ::handle<Geom_Curve> anEdgeCurve = BRep_Tool::Curve(theEdge, aFirst, aLast);
  if (anEdgeCurve.IsNull())
  {
    return false;
  }
  const double aTol   = std::max(theTol, BRep_Tool::Tolerance(theEdge));
  const double aStart = theCurve->FirstParameter();
  const double aStop  = theCurve->LastParameter();
  for (const double aPart : {0.0, 0.25, 0.5, 0.75, 1.0})
  {
    const gp_Pnt                aPoint = theCurve->Value(aStart + aPart * (aStop - aStart));
    GeomAPI_ProjectPointOnCurve aFoot(aPoint, anEdgeCurve, aFirst, aLast);
    if (aPart == 0.0 && aPoint.Distance(BRep_Tool::Pnt(theVertex)) <= aTol)
    {
      continue;
    }
    if (aFoot.NbPoints() == 0 || aFoot.LowerDistance() > aTol)
    {
      return false;
    }
    theEnd = aFoot.LowerDistanceParameter();
  }
  return anEdgeCurve->Value(theEnd).Distance(BRep_Tool::Pnt(aFirstV)) > aTol
         && anEdgeCurve->Value(theEnd).Distance(BRep_Tool::Pnt(aLastV)) > aTol;
}

//! How far round the circle of its curvature a wall is carried on past its end: a third of a half
//! turn. Carried on straight, a wall leaving the edge at 10 deg along an arc R10 meets a rounding
//! R1 5.7 back, before the edge starts; carried on round it meets it as the arc does.
constexpr double CARRIED_ROUND = M_PI / 3.0;

//! <theCurve> without the trims it is cut out by.
static occ::handle<Geom_Curve> ChFi3d_Untrimmed(const occ::handle<Geom_Curve>& theCurve)
{
  occ::handle<Geom_Curve> aCurve = theCurve;
  for (occ::handle<Geom_TrimmedCurve> aCut = occ::down_cast<Geom_TrimmedCurve>(aCurve);
       !aCut.IsNull();
       aCut = occ::down_cast<Geom_TrimmedCurve>(aCurve))
  {
    aCurve = aCut->BasisCurve();
  }
  return aCurve;
}

//! The surface of <theFace>, a wall extruded from a curve that ends, carried on past the end of
//! that curve by <theVertex> as far as <theReach>: along the circle of its curvature there, or
//! straight where it has none; a curve cut out of a longer one is that one first. A wall another
//! corner has carried on already (<theDStr>) is carried on from there, or left where it reaches as
//! far: the face keeps one surface, and the ends cut before stand on it. The parameters of the wall
//! stay as they were, the traces of its edges stand by them. Null for any other surface.
static occ::handle<Geom_Surface> ChFi3d_WallCarriedOn(const TopOpeBRepDS_DataStructure& theDStr,
                                                      const TopoDS_Face&                theFace,
                                                      const TopoDS_Vertex&              theVertex,
                                                      const double                      theReach)
{
  const occ::handle<Geom_SurfaceOfLinearExtrusion> aPlain =
    occ::down_cast<Geom_SurfaceOfLinearExtrusion>(BRep_Tool::Surface(theFace));
  if (aPlain.IsNull())
  {
    return occ::handle<Geom_Surface>();
  }
  const occ::handle<Geom_SurfaceOfLinearExtrusion> aWall =
    occ::down_cast<Geom_SurfaceOfLinearExtrusion>(aPlain->Copy());
  const occ::handle<Geom_Curve> anOwn = ChFi3d_Untrimmed(aPlain->BasisCurve());
  // a line and a circle have no end to be carried past
  if (occ::down_cast<Geom_BoundedCurve>(anOwn).IsNull() || anOwn->IsPeriodic())
  {
    aWall->SetBasisCurve(anOwn);
    return occ::handle<Geom_Surface>(aWall);
  }
  const GeomAPI_ProjectPointOnSurf anOnWall(BRep_Tool::Pnt(theVertex), aPlain);
  if (anOnWall.NbPoints() == 0)
  {
    return occ::handle<Geom_Surface>();
  }
  double aU = 0.0, aV = 0.0;
  anOnWall.LowerDistanceParameters(aU, aV);
  const bool isLast = anOwn->LastParameter() - aU < aU - anOwn->FirstParameter();
  gp_Pnt     anEnd;
  gp_Vec     aTangent, aSecond;
  anOwn->D2(isLast ? anOwn->LastParameter() : anOwn->FirstParameter(), anEnd, aTangent, aSecond);
  if (theReach <= Precision::Confusion() || aTangent.Magnitude() <= gp::Resolution())
  {
    return occ::handle<Geom_Surface>();
  }
  const double aSpeed  = aTangent.Magnitude();
  const gp_Vec anAlong = aTangent / (isLast ? aSpeed : -aSpeed);
  const gp_Vec aBend   = (aSecond - anAlong * aSecond.Dot(anAlong)) / (aSpeed * aSpeed);
  // an arc of CARRIED_ROUND is as many times longer than its chord
  const double aRound  = std::min(CARRIED_ROUND * theReach * aBend.Magnitude(), CARRIED_ROUND);
  const bool   isRound = aRound > Precision::Angular();
  gp_Pnt       aPast   = anEnd.Translated(anAlong * theReach);
  if (isRound)
  {
    const double aR = 1.0 / aBend.Magnitude();
    aPast           = anEnd.Translated(anAlong * (aR * std::sin(aRound))
                                       + aBend * (aR * aR * (1.0 - std::cos(aRound))));
  }

  const occ::handle<Geom_SurfaceOfLinearExtrusion> aCarried =
    theDStr.HasNewSurface(theFace)
      ? occ::down_cast<Geom_SurfaceOfLinearExtrusion>(theDStr.NewSurface(theFace))
      : occ::handle<Geom_SurfaceOfLinearExtrusion>();
  occ::handle<Geom_BoundedCurve> aCurve =
    occ::down_cast<Geom_BoundedCurve>((aCarried.IsNull() ? anOwn : aCarried->BasisCurve())->Copy());
  const auto anEndOf = [&aCurve, isLast]() {
    return isLast ? aCurve->EndPoint() : aCurve->StartPoint();
  };
  const double aFirst = aCurve->FirstParameter(), aLast = aCurve->LastParameter();
  const gp_Pnt aStart = aCurve->StartPoint(), aStop = aCurve->EndPoint();
  if (anEndOf().Distance(anEnd) < aPast.Distance(anEnd) - Precision::Confusion())
  {
    GeomLib::ExtendCurveToPoint(aCurve, aPast, isRound ? 2 : 1, isLast);
  }
  // turned that far it may still not reach: straight on
  if (isRound && anEndOf().Distance(anEnd) < theReach - Precision::Confusion())
  {
    gp_Pnt aTip;
    gp_Vec aWay;
    aCurve->D1(isLast ? aCurve->LastParameter() : aCurve->FirstParameter(), aTip, aWay);
    aWay.Normalize();
    GeomLib::ExtendCurveToPoint(aCurve,
                                aTip.Translated(aWay * (isLast ? theReach : -theReach)),
                                1,
                                isLast);
  }
  if (aCurve->Value(aFirst).Distance(aStart) > Precision::Confusion()
      || aCurve->Value(aLast).Distance(aStop) > Precision::Confusion())
  {
    return occ::handle<Geom_Surface>();
  }
  aWall->SetBasisCurve(aCurve);
  return occ::handle<Geom_Surface>(aWall);
}

//! How far from <theVertex>, the corner at the end <theIsFirst> of <theFd>, a wall may be met by
//! the line of contact of side <theS>: as far as that line starts at the other end.
static double ChFi3d_ReachOf(const occ::handle<ChFiDS_SurfData>& theFd,
                             const int                           theS,
                             const bool                          theIsFirst,
                             const TopoDS_Vertex&                theVertex)
{
  return theFd->Vertex(!theIsFirst, theS).Point().Distance(BRep_Tool::Pnt(theVertex));
}

//! Where a line of contact first meets the face at the end of its stripe.
enum class FirstMeeting
{
  AtItsEnd,      //!< at the end the stripe has, or nowhere
  BeforeItsEnd,  //!< the end the stripe has is a second meeting past it
  BeforeItsStart //!< behind the start the corner at the other end has cut the piece to
};

//! Where the line of contact of side <theS> of <theFd> first meets the surface of <theFace>, a wall
//! carried on past <theVertex> (ChFi3d_WallCarriedOn), on its way to the end <theIsFirst>. The
//! whole piece is looked over: where a straight edge 5 long is met by an arc R10 at 10 deg, the
//! first meeting of a rounding R2 stands 0.4 past its start. Where nothing is met on it and the
//! corner at the other end has cut the piece already - this side starts later than the other, off
//! every arc - it is looked over as far again behind its start: the line runs through the wall
//! along a chord and the corner stands on the first half of it, so the meeting is no farther back.
//! An edge 8 long met by arcs R13 at 12 and 23 deg, R2.26: cut to start at 5.02, met at 4.46.
//! Behind the start comes second: round 270 deg of a disc it is the end itself, a turn back.
static FirstMeeting ChFi3d_MeetsFirst(const TopOpeBRepDS_DataStructure&   theDStr,
                                      const occ::handle<ChFiDS_SurfData>& theFd,
                                      const int                           theS,
                                      const bool                          theIsFirst,
                                      const TopoDS_Face&                  theFace,
                                      const TopoDS_Vertex&                theVertex,
                                      const double                        theTol)
{
  const ChFiDS_FaceInterference& aFi = theFd->Interference(theS);
  if (aFi.LineIndex() == 0)
  {
    return FirstMeeting::AtItsEnd;
  }
  const occ::handle<Geom_Curve> aLine = theDStr.Curve(aFi.LineIndex()).Curve();
  if (aLine.IsNull())
  {
    return FirstMeeting::AtItsEnd;
  }
  occ::handle<Geom_Surface> aSurface =
    ChFi3d_WallCarriedOn(theDStr,
                         theFace,
                         theVertex,
                         ChFi3d_ReachOf(theFd, theS, theIsFirst, theVertex));
  if (aSurface.IsNull())
  {
    int isExtended = 0;
    aSurface       = BRep_Tool::Surface(theFace);
    ChFi3d_ExtendSurface(aSurface, isExtended);
  }
  const double anOwn = aFi.Parameter(!theIsFirst), anEnd = aFi.Parameter(theIsFirst);
  const double anOther   = theFd->Interference(3 - theS).Parameter(!theIsFirst);
  const bool   isCut     = !theFd->Vertex(!theIsFirst, theS).IsOnArc()
                           && (theIsFirst ? anOwn < anOther - Precision::PConfusion()
                                          : anOwn > anOther + Precision::PConfusion());
  const auto   isMetFrom = [&](const double theStart, const double theStop) {
    double aMet = 0.0;
    return (theIsFirst ? theStop < theStart : theStop > theStart)
           && ChFi3d_InterPlaneEdge(
             new GeomAdaptor_Surface(aSurface),
             new GeomAdaptor_Curve(aLine, std::min(theStart, theStop), std::max(theStart, theStop)),
             aMet,
             !theIsFirst,
             Precision::PConfusion())
           && aLine->Value(aMet).Distance(theFd->Vertex(theIsFirst, theS).Point()) > theTol
           && aLine->Value(aMet).Distance(aLine->Value(theStop)) > theTol;
  };
  if (isMetFrom(anOwn, anEnd))
  {
    return FirstMeeting::BeforeItsEnd;
  }
  return isCut && isMetFrom(2.0 * anOwn - anEnd, anOwn) ? FirstMeeting::BeforeItsStart
                                                        : FirstMeeting::AtItsEnd;
}

//=======================================================================
// function : PerformOneCorner
// purpose  : Calculate a corner with three edges and a fillet.
//           3 separate case: (22/07/94 only 1st is implemented)
//
//           - same concavity on three edges, intersection with the
//             face at end,
//           - concavity of 2 outgoing edges is opposite to the one of the fillet,
//             if the face at end is ready for that, the same in  case 1 on extended face,
//             otherwise a small cap is done with GeomFill,
//           - only one outgoing edge has concavity opposed to the edge of the
//             fillet and the third edge, the top of the corner is reread
//             in the empty of the fillet and closed, either by extending the face
//             at end if it is plane and orthogonal to the
//             guiding edge, or by a cap of type GeomFill.
//
//           <thePrepareOnSame> means that only needed thing is redefinition
//           of intersection pameter of OnSame-Stripe with <Arcprol>
//           (eap, Arp 9 2002, occ266)
//=======================================================================

void ChFi3d_Builder::PerformOneCorner(const int Index, const bool thePrepareOnSame)
{
  TopOpeBRepDS_DataStructure& DStr = myDS->ChangeDS();

#ifdef OCCT_DEBUG
  OSD_Chronometer ch; // init perf for PerformSetOfKPart
#endif
  // the top,
  const TopoDS_Vertex& Vtx = myVDataMap.FindKey(Index);
  // The fillet is returned,
  NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator StrIt;
  StrIt.Initialize(myVDataMap(Index));
  if (!ChFi3d_SelectStripe(StrIt, Vtx, thePrepareOnSame))
  {
    return;
  }
  occ::handle<ChFiDS_Stripe>                          stripe = StrIt.Value();
  const occ::handle<ChFiDS_Spine>                     spine  = stripe->Spine();
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& SeqFil =
    stripe->ChangeSetOfSurfData()->ChangeSequence();
  // SurfData and its CommonPoints,
  int sens = 0;

  // Choose proper SurfData
  int  num     = ChFi3d_IndexOfSurfData(Vtx, stripe, sens);
  bool isfirst = (sens == 1);
  if (isfirst)
  {
    for (; num < SeqFil.Length()
           && ((SeqFil.Value(num)->IndexOfS1() == 0) || (SeqFil.Value(num)->IndexOfS2() == 0));)
    {
      SeqFil.Remove(num); // The surplus is removed
    }
  }
  else
  {
    for (; num > 1
           && ((SeqFil.Value(num)->IndexOfS1() == 0) || (SeqFil.Value(num)->IndexOfS2() == 0));)
    {
      SeqFil.Remove(num); // The surplus is removed
      num--;
    }
  }

  occ::handle<ChFiDS_SurfData>& Fd  = SeqFil.ChangeValue(num);
  ChFiDS_CommonPoint&           CV1 = Fd->ChangeVertex(isfirst, 1);
  ChFiDS_CommonPoint&           CV2 = Fd->ChangeVertex(isfirst, 2);
  // To evaluate the new points.
  Bnd_Box box1, box2;

  // The cases of cap and intersection are processed separately.
  // ----------------------------------------------------------
  ChFiDS_State stat;
  if (isfirst)
  {
    stat = spine->FirstStatus();
  }
  else
  {
    stat = spine->LastStatus();
  }
  bool        onsame = (stat == ChFiDS_OnSame);
  // An end on the same side whose two points already lie on edges of one face other than the
  // stripe's own, two edges of it, one or both at the vertex, is an end on that face: the walk
  // ended on its edges beyond the edge the OnSame path extends (both at the vertex where a short
  // edge of a plate R0.5 between feet of bosses R1.5 to R3 ends on the boss wall, its upper and
  // lower edges both reaching the vertex: refused as an intersection not found before). Taken
  // OnSame, the closing piece laid along the extended edge runs back through it and into the next
  // edge, and the wires of both faces beside it double back (an edge of a plate R2 between two
  // bosses whose feet are rounded R1 before: the plate's side and the boss walls self-intersecting
  // at 11545.319 mm^3). Ended on the face, the edge is cut at the point and the body is sound at
  // the same volume.
  // An end past an earlier meeting with that face is none: the straight edge of a wall met by one
  // arc of 120 deg at a reentrant corner, the line of contact runs inside the wall past the corner
  // and out through the far end of the arc. Ended there, a rounding R2 at 80 deg took 1019 mm^3 off
  // in place of 3.88; ended OnSame it is cut by the wall of the arc carried on past the corner
  if (onsame && CV1.IsOnArc() && CV2.IsOnArc())
  {
    const auto atVertex = [&Vtx](const TopoDS_Edge& theArc) {
      return TopExp::FirstVertex(theArc).IsSame(Vtx) || TopExp::LastVertex(theArc).IsSame(Vtx);
    };
    TopoDS_Face anEndFace;
    if (!CV1.Arc().IsSame(CV2.Arc()) && (atVertex(CV1.Arc()) || atVertex(CV2.Arc()))
        && FindFace(Vtx, CV1, CV2, anEndFace) && !anEndFace.IsSame(DStr.Shape(Fd->IndexOfS1()))
        && !anEndFace.IsSame(DStr.Shape(Fd->IndexOfS2())))
    {
      onsame = false;
      for (const int aSide : {1, 2})
      {
        const FirstMeeting aFirst =
          ChFi3d_MeetsFirst(DStr, Fd, aSide, isfirst, anEndFace, Vtx, 10 * tolapp3d);
        if (aFirst == FirstMeeting::BeforeItsStart)
        {
          throw StdFail_NotDone("OneCorner : the ends of the rounding pass each other");
        }
        onsame = onsame || aFirst == FirstMeeting::BeforeItsEnd;
      }
    }
  }
  TopoDS_Face Fv, Fad, Fop;
  TopoDS_Edge Arcpiv, Arcprol, Arcspine;
  if (isfirst)
  {
    Arcspine = spine->Edges(1);
  }
  else
  {
    Arcspine = spine->Edges(spine->NbEdges());
  }
  TopAbs_Orientation               OArcprolv = TopAbs_FORWARD, OArcprolop = TopAbs_FORWARD;
  int                              ICurve;
  occ::handle<BRepAdaptor_Surface> HBs  = new BRepAdaptor_Surface();
  occ::handle<BRepAdaptor_Surface> HBad = new BRepAdaptor_Surface();
  occ::handle<BRepAdaptor_Surface> HBop = new BRepAdaptor_Surface();
  BRepAdaptor_Surface&             Bs   = *HBs;
  BRepAdaptor_Surface&             Bad  = *HBad;
  BRepAdaptor_Surface&             Bop  = *HBop;
  occ::handle<Geom_Curve>          Cc;
  occ::handle<Geom2d_Curve>        Pc, Ps;
  double                           Ubid, Vbid; //,mu,Mu,mv,Mv;
  double                           Udeb = 0., Ufin = 0.;
  //  gp_Pnt2d UVf1,UVl1,UVf2,UVl2;
  //  double Du,Dv,Step;
  bool inters  = true;
  // the end of a piece rolled on the edge of a slanted side, cut by the side at its fold
  bool aRolledCut = false;
  // an end of a side laid on the ridge of two roundings stands on no arc (ChFi3d_LayRidges)
  bool isOffArc1 = false, isOffArc2 = false;
  int  IFadArc = 1, IFopArc = 2;
  Fop = TopoDS::Face(DStr.Shape(Fd->Index(IFopArc)));
  TopExp_Explorer ex;

#ifdef OCCT_DEBUG
  ChFi3d_InitChron(ch); // init perf condition  if (onsame)
#endif

  if (onsame)
  {
    if (!CV1.IsOnArc() && !CV2.IsOnArc())
    {
      throw Standard_ConstructionError("Corner OnSame : no point on arc");
    }
    else if (CV1.IsOnArc() && CV2.IsOnArc())
    {
      bool sur1 = false, sur2 = false;
      for (ex.Init(CV1.Arc(), TopAbs_VERTEX); ex.More(); ex.Next())
      {
        if (Vtx.IsSame(ex.Current()))
        {
          sur1 = true;
          break;
        }
      }
      for (ex.Init(CV2.Arc(), TopAbs_VERTEX); ex.More(); ex.Next())
      {
        if (Vtx.IsSame(ex.Current()))
        {
          sur2 = true;
          break;
        }
      }
      if (sur1 && sur2)
      {
        TopoDS_Edge E[3];
        E[0] = CV1.Arc();
        E[1] = CV2.Arc();
        E[2] = Arcspine;
        if (ChFi3d_EdgeState(E, myEFMap, &myFaceTools) != ChFiDS_OnDiff)
        {
          IFadArc = 2;
        }
      }
      else if (sur2)
      {
        IFadArc = 2;
      }
    }
    else if (CV2.IsOnArc())
    {
      IFadArc = 2;
    }
    IFopArc = 3 - IFadArc;

    Arcpiv = Fd->Vertex(isfirst, IFadArc).Arc();
    Fad    = TopoDS::Face(DStr.Shape(Fd->Index(IFadArc)));
    Fop    = TopoDS::Face(DStr.Shape(Fd->Index(IFopArc)));
    NCollection_List<TopoDS_Shape>::Iterator It;
    // The face at end is returned without check of its unicity.
    for (It.Initialize(myEFMap(Arcpiv)); It.More(); It.Next())
    {
      if (!Fad.IsSame(It.Value()))
      {
        Fv = TopoDS::Face(It.Value());
        break;
      }
    }

    // Does the face at bout contain the Vertex ?
    bool isinface = false;
    for (ex.Init(Fv, TopAbs_VERTEX); ex.More(); ex.Next())
    {
      if (ex.Current().IsSame(Vtx))
      {
        isinface = true;
        break;
      }
    }
    if (!isinface && Fd->Vertex(isfirst, 3 - IFadArc).IsOnArc())
    {
      IFadArc = 3 - IFadArc;
      IFopArc = 3 - IFopArc;
      Arcpiv  = Fd->Vertex(isfirst, IFadArc).Arc();
      Fad     = TopoDS::Face(DStr.Shape(Fd->Index(IFadArc)));
      Fop     = TopoDS::Face(DStr.Shape(Fd->Index(IFopArc)));
      // NCollection_List<TopoDS_Shape>::Iterator It;
      // The face at end is returned without check of its unicity.
      for (It.Initialize(myEFMap(Arcpiv)); It.More(); It.Next())
      {
        if (!Fad.IsSame(It.Value()))
        {
          Fv = TopoDS::Face(It.Value());
          break;
        }
      }
    }

    // a piece rolled on the edge of a side slanted to a support, cut at its fold
    // (ChFi3d_EndAtTheFold): the face on that side of it is the side, the edge its own; the side
    // cuts it, the face beyond the edge is the one along it
    if (myRunOutCuts.Contains(Vtx) && (IFadArc == 1 ? Fd->IsOnCurve1() : Fd->IsOnCurve2()))
    {
      const int anOn = IFadArc == 1 ? Fd->IndexOfC1() : Fd->IndexOfC2();
      if (DStr.Shape(anOn).IsSame(Arcpiv))
      {
        const TopoDS_Face aSide = Fad;
        Fad                     = Fv;
        Fv                      = aSide;
        aRolledCut              = true;
      }
    }
    if (Fv.IsNull())
    {
      throw StdFail_NotDone("OneCorner : face at end not found");
    }

    Fv.Orientation(TopAbs_FORWARD);
    Fad.Orientation(TopAbs_FORWARD);
    Fop.Orientation(TopAbs_FORWARD);

    // The edge that will be extended is returned.
    for (It.Initialize(myVEMap(Vtx)); It.More() && Arcprol.IsNull(); It.Next())
    {
      if (!Arcpiv.IsSame(It.Value()))
      {
        for (ex.Init(Fv, TopAbs_EDGE); ex.More(); ex.Next())
        {
          if (It.Value().IsSame(ex.Current()))
          {
            Arcprol   = TopoDS::Edge(It.Value());
            OArcprolv = ex.Current().Orientation();
            break;
          }
        }
      }
    }
    if (Arcprol.IsNull()) /*throw StdFail_NotDone("OneCorner : edge a prolonger non trouve");*/
    {
      PerformIntersectionAtEnd(Index);
      return;
    }
    for (ex.Init(Fop, TopAbs_EDGE); ex.More(); ex.Next())
    {
      if (Arcprol.IsSame(ex.Current()))
      {
        OArcprolop = ex.Current().Orientation();
        break;
      }
    }
    TopoDS_Face               FFv;
    double                    tol;
    int                       prol = 0;
    BRep_Builder              BRE;
    occ::handle<Geom_Surface> Sface;
    Sface = BRep_Tool::Surface(Fv);
    ChFi3d_ExtendSurface(Sface, prol);
    // a wall that ends at the corner is carried on past it where the line of contact meets it
    // there, and stays as it is where the line meets the wall itself
    const occ::handle<Geom_Surface> aCarried =
      ChFi3d_WallCarriedOn(DStr, Fv, Vtx, ChFi3d_ReachOf(Fd, IFopArc, isfirst, Vtx));
    const int aLineOp = Fd->Interference(IFopArc).LineIndex();
    if (!aCarried.IsNull() && aLineOp != 0)
    {
      ChFiDS_FaceInterference aFi = Fd->Interference(IFopArc);
      ChFiDS_CommonPoint      aPoint;
      gp_Pnt2d                anUV;
      double                  aMet = Fd->Interference(IFadArc).Parameter(isfirst);
      double                  aU1 = 0.0, aU2 = 0.0, aV1 = 0.0, aV2 = 0.0;
      Sface->Bounds(aU1, aU2, aV1, aV2);
      if (Update(new GeomAdaptor_Surface(aCarried),
                 ChFi3d_ContactToMeet(DStr.Curve(aLineOp).Curve(), aFi),
                 aFi,
                 aPoint,
                 anUV,
                 isfirst,
                 aMet)
          && (anUV.X() < aU1 - Precision::PConfusion() || anUV.X() > aU2 + Precision::PConfusion()))
      {
        Sface = aCarried;
        prol  = 3;
      }
    }
    tol = BRep_Tool::Tolerance(Fv);
    BRE.MakeFace(FFv, Sface, tol);
    if (prol)
    {
      Bs.Initialize(FFv, false);
      DStr.SetNewSurface(Fv, Sface);
    }
    else
    {
      Bs.Initialize(Fv, false);
    }
    Bad.Initialize(Fad);
    Bop.Initialize(Fop);
  }
  // in case of OnSame it is necessary to modify the CommonPoint
  // in the empty and its parameter in the FaceInterference.
  // They are both returned in non const references. Attention the modifications are done behind
  // de CV1,CV2,Fi1,Fi2.
  ChFiDS_CommonPoint&      CPopArc = Fd->ChangeVertex(isfirst, IFopArc);
  ChFiDS_FaceInterference& FiopArc = Fd->ChangeInterference(IFopArc);
  ChFiDS_CommonPoint&      CPadArc = Fd->ChangeVertex(isfirst, IFadArc);
  ChFiDS_FaceInterference& FiadArc = Fd->ChangeInterference(IFadArc);
  // the parameter of the vertex in the air is initialiced with the value of
  // its opposite (point on arc).
  double                           wop = Fd->ChangeInterference(IFadArc).Parameter(isfirst);
  occ::handle<Geom_Curve>          c3df;
  occ::handle<GeomAdaptor_Surface> HGs =
    new GeomAdaptor_Surface(DStr.Surface(Fd->Surf()).Surface());
  gp_Pnt2d p2dbout;

  if (onsame)
  {

    ChFiDS_CommonPoint saveCPopArc = CPopArc;
    c3df                           = DStr.Curve(FiopArc.LineIndex()).Curve();

    inters = IntersUpdateOnSame(HGs,
                                HBs,
                                c3df,
                                Fop,
                                Fv,
                                Arcprol,
                                Vtx,
                                isfirst,
                                10 * tolapp3d, // in
                                FiopArc,
                                CPopArc,
                                p2dbout,
                                wop); // out

    occ::handle<BRepAdaptor_Curve2d> pced = new BRepAdaptor_Curve2d();
    pced->Initialize(CPadArc.Arc(), Fv);
    // in the case of degenerated Fi, parameter difference can be even negative (eap, occ293)
    // the side of a piece rolled on its edge is that edge: there is nothing to find on it
    if ((FiadArc.LastParameter() - FiadArc.FirstParameter()) > 10 * tolesp && !aRolledCut)
    {
      Update(HBs, pced, HGs, FiadArc, CPadArc, isfirst);
    }

    if (thePrepareOnSame)
    {
      // saveCPopArc.SetParameter(wop);
      saveCPopArc.SetPoint(CPopArc.Point());
      CPopArc = saveCPopArc;
      return;
    }
  }
  else
  {
    inters = FindFace(Vtx, CV1, CV2, Fv, Fop);
    // one end point on an arc, the other off every arc (laid on a ridge): the face at the end is
    // the face of the arc other than the face of the stripe on that side
    if (!inters && CV1.IsOnArc() != CV2.IsOnArc())
    {
      const ChFiDS_CommonPoint& anOn  = CV1.IsOnArc() ? CV1 : CV2;
      const int                 anOnS = CV1.IsOnArc() ? 1 : 2;
      for (NCollection_List<TopoDS_Shape>::Iterator aF(myEFMap(anOn.Arc())); aF.More(); aF.Next())
      {
        if (!aF.Value().IsSame(DStr.Shape(Fd->Index(anOnS))))
        {
          Fv = TopoDS::Face(aF.Value());
        }
      }
      // the point off the arcs stands on that face, or this is no end of a ridge: the general path
      const ChFiDS_CommonPoint& anOff = CV1.IsOnArc() ? CV2 : CV1;
      if (!Fv.IsNull())
      {
        GeomAPI_ProjectPointOnSurf anOnFv(anOff.Point(), BRep_Tool::Surface(Fv));
        if (anOnFv.NbPoints() == 0 || anOnFv.LowerDistance() > std::max(anOff.Tolerance(), tolesp))
        {
          Fv.Nullify();
        }
      }
      inters    = !Fv.IsNull();
      isOffArc1 = inters && !CV1.IsOnArc();
      isOffArc2 = inters && !CV2.IsOnArc();
    }
    if (!inters)
    {
      PerformIntersectionAtEnd(Index);
      return;
    }
    Bs.Initialize(Fv);
    occ::handle<BRepAdaptor_Curve2d> pced = new BRepAdaptor_Curve2d();
    if (!isOffArc1)
    {
      pced->Initialize(CV1.Arc(), Fv);
      Update(HBs, pced, HGs, Fd->ChangeInterferenceOnS1(), CV1, isfirst);
    }
    if (!isOffArc2)
    {
      pced->Initialize(CV2.Arc(), Fv);
      Update(HBs, pced, HGs, Fd->ChangeInterferenceOnS2(), CV2, isfirst);
    }
  }

#ifdef OCCT_DEBUG
  ChFi3d_ResultChron(ch, t_same); // result perf condition if (same)
  ChFi3d_InitChron(ch);           // init perf condition if (inters)
#endif

  TopoDS_Edge                    edgecouture;
  bool                           couture, intcouture = false;
  double                         tolreached = tolapp3d;
  double                         par1 = 0., par2 = 0.;
  int                            indpt = 0, Icurv1 = 0, Icurv2 = 0;
  occ::handle<Geom_TrimmedCurve> curv1, curv2;
  occ::handle<Geom2d_Curve>      c2d1, c2d2;

  int Isurf = Fd->Surf();

  if (inters)
  {
    HGs                                = ChFi3d_BoundSurf(DStr, Fd, 1, 2);
    const ChFiDS_FaceInterference& Fi1 = Fd->InterferenceOnS1();
    const ChFiDS_FaceInterference& Fi2 = Fd->InterferenceOnS2();
    NCollection_Array1<double>     Pardeb(1, 4), Parfin(1, 4);
    gp_Pnt2d                       pfil1, pfac1, pfil2, pfac2;
    occ::handle<Geom2d_Curve>      Hc1, Hc2;
    // an end off the arcs lies on the face at the end: its point there by projection
    const auto anOnFaceAtEnd = [&Fv](const gp_Pnt& theP) {
      GeomAPI_ProjectPointOnSurf aProj(theP, BRep_Tool::Surface(Fv));
      double                     aU = 0.0, aV = 0.0;
      aProj.LowerDistanceParameters(aU, aV);
      return gp_Pnt2d(aU, aV);
    };
    if (isOffArc1)
    {
      pfac1 = anOnFaceAtEnd(CV1.Point());
    }
    else if (onsame && IFopArc == 1)
    {
      pfac1 = p2dbout;
    }
    else
    {
      Hc1 = BRep_Tool::CurveOnSurface(CV1.Arc(), Fv, Ubid, Ubid);
      if (Hc1.IsNull())
      {
        throw Standard_ConstructionError("Failed to get p-curve of edge");
      }
      pfac1 = Hc1->Value(CV1.ParameterOnArc());
    }
    if (isOffArc2)
    {
      pfac2 = anOnFaceAtEnd(CV2.Point());
    }
    else if (onsame && IFopArc == 2)
    {
      pfac2 = p2dbout;
    }
    else
    {
      Hc2 = BRep_Tool::CurveOnSurface(CV2.Arc(), Fv, Ubid, Ubid);
      if (Hc2.IsNull())
      {
        throw Standard_ConstructionError("Failed to get p-curve of edge");
      }
      pfac2 = Hc2->Value(CV2.ParameterOnArc());
    }
    if (Fi1.LineIndex() != 0)
    {
      pfil1 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(isfirst));
    }
    else
    {
      pfil1 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(!isfirst));
    }
    if (Fi2.LineIndex() != 0)
    {
      pfil2 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(isfirst));
    }
    else
    {
      pfil2 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(!isfirst));
    }
    if (onsame)
    {
      ChFi3d_Recale(Bs, pfac1, pfac2, (IFadArc == 1));
    }

    Pardeb(1) = pfil1.X();
    Pardeb(2) = pfil1.Y();
    Pardeb(3) = pfac1.X();
    Pardeb(4) = pfac1.Y();
    Parfin(1) = pfil2.X();
    Parfin(2) = pfil2.Y();
    Parfin(3) = pfac2.X();
    Parfin(4) = pfac2.Y();

    double uu1, uu2, vv1, vv2;
    ChFi3d_Boite(pfac1, pfac2, uu1, uu2, vv1, vv2);
    ChFi3d_BoundFac(Bs, uu1, uu2, vv1, vv2);

    if (!ChFi3d_ComputeCurves(HGs, HBs, Pardeb, Parfin, Cc, Ps, Pc, tolapp3d, tol2d, tolreached))
    {
      throw Standard_Failure("OneCorner : echec calcul intersection");
    }

    Udeb = Cc->FirstParameter();
    Ufin = Cc->LastParameter();

    //  determine if the curve has an intersection with edge of sewing

    ChFi3d_Couture(Fv, couture, edgecouture);

    if (couture && !BRep_Tool::Degenerated(edgecouture))
    {

      // double Ubid,Vbid;
      occ::handle<Geom_Curve>        C     = BRep_Tool::Curve(edgecouture, Ubid, Vbid);
      occ::handle<Geom_TrimmedCurve> Ctrim = new Geom_TrimmedCurve(C, Ubid, Vbid);
      GeomAdaptor_Curve              cur1(Ctrim->BasisCurve());
      GeomAdaptor_Curve              cur2(Cc);
      Extrema_ExtCC                  extCC(cur1, cur2);
      // parallel extrema - a curve along the seam - hold no points and no crossing
      if (extCC.IsDone() && !extCC.IsParallel() && extCC.NbExt() != 0)
      {
        int    imin     = 0;
        double distmin2 = RealLast();
        for (int i = 1; i <= extCC.NbExt(); i++)
        {
          if (extCC.SquareDistance(i) < distmin2)
          {
            distmin2 = extCC.SquareDistance(i);
            imin     = i;
          }
        }
        if (distmin2 <= Precision::SquareConfusion())
        {
          Extrema_POnCurv ponc1, ponc2;
          extCC.Points(imin, ponc1, ponc2);
          par1       = ponc1.Parameter();
          par2       = ponc2.Parameter();
          double Tol = 1.e-4;
          if (std::abs(par2 - Udeb) > Tol && std::abs(Ufin - par2) > Tol)
          {
            gp_Pnt             P1 = ponc1.Value();
            TopOpeBRepDS_Point tpoint(P1, Tol);
            indpt      = DStr.AddPoint(tpoint);
            intcouture = true;
            curv1      = new Geom_TrimmedCurve(Cc, Udeb, par2);
            curv2      = new Geom_TrimmedCurve(Cc, par2, Ufin);
            TopOpeBRepDS_Curve tcurv1(curv1, tolreached);
            TopOpeBRepDS_Curve tcurv2(curv2, tolreached);
            Icurv1 = DStr.AddCurve(tcurv1);
            Icurv2 = DStr.AddCurve(tcurv2);
          }
        }
      }
    }
  }
  else
  { // (!inters)
    throw Standard_NotImplemented("OneCorner : bouchon non ecrit");
  }
  int                IShape = DStr.AddShape(Fv);
  TopAbs_Orientation Et     = TopAbs_FORWARD;
  if (IFadArc == 1 && !isOffArc1)
  {
    TopExp_Explorer Exp;
    for (Exp.Init(Fv.Oriented(TopAbs_FORWARD), TopAbs_EDGE); Exp.More(); Exp.Next())
    {
      if (Exp.Current().IsSame(CV1.Arc()))
      {
        Et = TopAbs::Reverse(TopAbs::Compose(Exp.Current().Orientation(), CV1.TransitionOnArc()));
        break;
      }
    }
  }
  else
  {
    TopExp_Explorer Exp;
    for (Exp.Init(Fv.Oriented(TopAbs_FORWARD), TopAbs_EDGE); Exp.More(); Exp.Next())
    {
      if (Exp.Current().IsSame(CV2.Arc()))
      {
        Et = TopAbs::Compose(Exp.Current().Orientation(), CV2.TransitionOnArc());
        break;
      }
    }

    //
  }

#ifdef OCCT_DEBUG
  ChFi3d_ResultChron(ch, t_inter); // result perf condition if (inter)
  ChFi3d_InitChron(ch);            // init perf condition  if (onsame && inters)
#endif

  stripe->SetIndexPoint(ChFi3d_IndexPointInDS(CV1, DStr), isfirst, 1);
  stripe->SetIndexPoint(ChFi3d_IndexPointInDS(CV2, DStr), isfirst, 2);

  if (!intcouture)
  {
    // there is no intersection with the sewing edge
    // the curve Cc is stored in the stripe
    // the storage in the DS is not done by FILDS.

    TopOpeBRepDS_Curve Tc(Cc, tolreached);
    ICurve = DStr.AddCurve(Tc);
    occ::handle<TopOpeBRepDS_SurfaceCurveInterference> Interfc =
      ChFi3d_FilCurveInDS(ICurve, IShape, Pc, Et);

    // 31/01/02 akm vvv : (OCC119) Prevent the builder from creating
    //                    intersecting fillets - they are bad.
    Geom2dInt_GInter    anIntersector;
    Geom2dAdaptor_Curve aCorkPCurve(Pc, Udeb, Ufin);

    // Take all the interferences with faces from all the stripes
    // and look if their pcurves intersect our cork pcurve.
    // Unfortunately, by this moment they do not exist in DStr.
    NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator aStrIt(myListStripe);
    for (; aStrIt.More(); aStrIt.Next())
    {
      occ::handle<ChFiDS_Stripe> aCheckStripe = aStrIt.Value();
      occ::handle<NCollection_HSequence<occ::handle<ChFiDS_SurfData>>> aSeqData =
        aCheckStripe->SetOfSurfData();
      // Loop on parts of the stripe
      int iPart;
      for (iPart = 1; iPart <= aSeqData->Length(); iPart++)
      {
        occ::handle<ChFiDS_SurfData> aData = aSeqData->Value(iPart);
        Geom2dAdaptor_Curve          anOtherPCurve;
        // the piece cut at its fold borders the side along the edge the cut touches at its end
        if (aRolledCut && aData == Fd)
        {
          continue;
        }
        if (IShape == aData->IndexOfS1())
        {
          const occ::handle<Geom2d_Curve>& aPCurve = aData->InterferenceOnS1().PCurveOnFace();
          if (aPCurve.IsNull())
          {
            continue;
          }

          anOtherPCurve.Load(aPCurve,
                             aData->InterferenceOnS1().FirstParameter(),
                             aData->InterferenceOnS1().LastParameter());
        }
        else if (IShape == aData->IndexOfS2())
        {
          const occ::handle<Geom2d_Curve>& aPCurve = aData->InterferenceOnS2().PCurveOnFace();
          if (aPCurve.IsNull())
          {
            continue;
          }

          anOtherPCurve.Load(aPCurve,
                             aData->InterferenceOnS2().FirstParameter(),
                             aData->InterferenceOnS2().LastParameter());
        }
        else
        {
          // Normal case - no common surface
          continue;
        }
        if (IsEqual(anOtherPCurve.LastParameter(), anOtherPCurve.FirstParameter()))
        {
          // Degenerates
          continue;
        }
        anIntersector.Perform(aCorkPCurve, anOtherPCurve, tol2d, Precision::PConfusion());
        if (ChFi3d_HasTransversalIntersection(anIntersector))
        {
          throw StdFail_NotDone("OneCorner : fillets have too big radiuses");
        }
        bool isCorkStart  = false;
        bool isOtherStart = false;
        if (ChFi3d_HasCommonEndpoint(anIntersector,
                                     aCorkPCurve,
                                     anOtherPCurve,
                                     tol2d,
                                     isCorkStart,
                                     isOtherStart))
        {
          const int anOtherCurveIndex = IShape == aData->IndexOfS1()
                                          ? aData->InterferenceOnS1().LineIndex()
                                          : aData->InterferenceOnS2().LineIndex();
          if (anOtherCurveIndex > 0)
          {
            DStr.MergeEquivalentCurvePoints(ICurve, isCorkStart, anOtherCurveIndex, isOtherStart);
          }
        }
      }
    }
    NCollection_List<occ::handle<TopOpeBRepDS_Interference>>::Iterator anIter(
      DStr.ChangeShapeInterferences(IShape));
    for (; anIter.More(); anIter.Next())
    {
      occ::handle<TopOpeBRepDS_SurfaceCurveInterference> anOtherIntrf =
        occ::down_cast<TopOpeBRepDS_SurfaceCurveInterference>(anIter.Value());
      // We need only interferences between cork face and curves
      // of intersection with another fillet surfaces
      if (anOtherIntrf.IsNull())
      {
        continue;
      }
      // Look if there is an intersection between pcurves
      occ::handle<Geom_TrimmedCurve> anOtherCur =
        occ::down_cast<Geom_TrimmedCurve>(DStr.Curve(anOtherIntrf->Geometry()).Curve());
      if (anOtherCur.IsNull())
      {
        continue;
      }
      Geom2dAdaptor_Curve anOtherPCurve(anOtherIntrf->PCurve(),
                                        anOtherCur->FirstParameter(),
                                        anOtherCur->LastParameter());
      anIntersector.Perform(aCorkPCurve, anOtherPCurve, tol2d, Precision::PConfusion());
      // two corks meeting at an end of both (the ridge of two stripes) do not cross
      bool isCrossing = ChFi3d_HasTransversalIntersection(anIntersector);
      if (isCrossing)
      {
        // ten 2d tolerances: the corks of two stripes laid on one ridge end at the one point of the
        // ridge's end, each to within its own approximation
        const double anEndsMeet = 10.0 * tol2d;
        const auto   anAtEnd = [anEndsMeet](const Geom2dAdaptor_Curve& theC, const gp_Pnt2d& theP) {
          return theP.Distance(theC.Value(theC.FirstParameter())) <= anEndsMeet
                 || theP.Distance(theC.Value(theC.LastParameter())) <= anEndsMeet;
        };
        isCrossing = false;
        for (int k = 1; k <= anIntersector.NbPoints(); ++k)
        {
          const gp_Pnt2d aP = anIntersector.Point(k).Value();
          if (!(anAtEnd(aCorkPCurve, aP) && anAtEnd(anOtherPCurve, aP)))
          {
            isCrossing = true;
          }
        }
      }
      if (isCrossing)
      {
        throw StdFail_NotDone("OneCorner : fillets have too big radiuses");
      }
      bool isCorkStart  = false;
      bool isOtherStart = false;
      if (ChFi3d_HasCommonEndpoint(anIntersector,
                                   aCorkPCurve,
                                   anOtherPCurve,
                                   tol2d,
                                   isCorkStart,
                                   isOtherStart))
      {
        DStr.MergeEquivalentCurvePoints(ICurve,
                                        isCorkStart,
                                        anOtherIntrf->Geometry(),
                                        isOtherStart);
      }
    }
    // 31/01/02 akm ^^^
    DStr.ChangeShapeInterferences(IShape).Append(Interfc);
    //// modified by jgv, 26.03.02 for OCC32 ////
    ChFiDS_CommonPoint CV[2];
    CV[0] = CV1;
    CV[1] = CV2;
    for (int i = 0; i < 2; i++)
    {
      if (CV[i].IsOnArc() && ChFi3d_IsPseudoSeam(CV[i].Arc(), Fv))
      {
        gp_Pnt2d                  pfac1, PcF, PcL;
        gp_Vec2d                  DerPc, DerHc;
        double                    first, last, prm1, prm2;
        bool                      onfirst, FirstToPar;
        occ::handle<Geom2d_Curve> Hc = BRep_Tool::CurveOnSurface(CV[i].Arc(), Fv, first, last);
        if (Hc.IsNull())
        {
          throw Standard_ConstructionError("Failed to get p-curve of edge");
        }
        pfac1   = Hc->Value(CV[i].ParameterOnArc());
        PcF     = Pc->Value(Udeb);
        PcL     = Pc->Value(Ufin);
        onfirst = pfac1.Distance(PcF) < pfac1.Distance(PcL);
        if (onfirst)
        {
          Pc->D1(Udeb, PcF, DerPc);
        }
        else
        {
          Pc->D1(Ufin, PcL, DerPc);
          DerPc.Reverse();
        }
        Hc->D1(CV[i].ParameterOnArc(), pfac1, DerHc);
        if (DerHc.Dot(DerPc) > 0.)
        {
          prm1       = CV[i].ParameterOnArc();
          prm2       = last;
          FirstToPar = false;
        }
        else
        {
          prm1       = first;
          prm2       = CV[i].ParameterOnArc();
          FirstToPar = true;
        }
        occ::handle<Geom_Curve> Ct = BRep_Tool::Curve(CV[i].Arc(), first, last);
        Ct                         = new Geom_TrimmedCurve(Ct, prm1, prm2);
        double                                           toled = BRep_Tool::Tolerance(CV[i].Arc());
        TopOpeBRepDS_Curve                               tcurv(Ct, toled);
        occ::handle<TopOpeBRepDS_CurvePointInterference> Interfp1, Interfp2;
        int                                              indcurv;
        indcurv       = DStr.AddCurve(tcurv);
        int indpoint  = (isfirst) ? stripe->IndexFirstPointOnS1() : stripe->IndexLastPointOnS1();
        int indvertex = DStr.AddShape(Vtx);
        if (FirstToPar)
        {
          Interfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD, indcurv, indvertex, prm1, true);
          Interfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED, indcurv, indpoint, prm2, false);
        }
        else
        {
          Interfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD, indcurv, indpoint, prm1, false);
          Interfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED, indcurv, indvertex, prm2, true);
        }
        DStr.ChangeCurveInterferences(indcurv).Append(Interfp1);
        DStr.ChangeCurveInterferences(indcurv).Append(Interfp2);
        int indface = DStr.AddShape(Fv);
        Interfc     = ChFi3d_FilCurveInDS(indcurv, indface, Hc, CV[i].Arc().Orientation());
        DStr.ChangeShapeInterferences(indface).Append(Interfc);
        TopoDS_Edge aLocalEdge = CV[i].Arc();
        aLocalEdge.Reverse();
        occ::handle<Geom2d_Curve> HcR = BRep_Tool::CurveOnSurface(aLocalEdge, Fv, first, last);
        if (HcR.IsNull())
        {
          throw Standard_ConstructionError("Failed to get p-curve of edge");
        }
        Interfc = ChFi3d_FilCurveInDS(indcurv, indface, HcR, aLocalEdge.Orientation());
        DStr.ChangeShapeInterferences(indface).Append(Interfc);
        // modify degenerated edge
        bool            DegenExist = false;
        TopoDS_Edge     Edeg;
        TopExp_Explorer Explo(Fv, TopAbs_EDGE);
        for (; Explo.More(); Explo.Next())
        {
          const TopoDS_Edge& Ecur = TopoDS::Edge(Explo.Current());
          if (BRep_Tool::Degenerated(Ecur))
          {
            TopoDS_Vertex Vf, Vl;
            TopExp::Vertices(Ecur, Vf, Vl);
            if (Vf.IsSame(Vtx) || Vl.IsSame(Vtx))
            {
              DegenExist = true;
              Edeg       = Ecur;
              break;
            }
          }
        }
        if (DegenExist)
        {
          double                    fd, ld;
          occ::handle<Geom2d_Curve> Cd = BRep_Tool::CurveOnSurface(Edeg, Fv, fd, ld);
          if (Cd.IsNull())
          {
            throw Standard_ConstructionError("Failed to get p-curve of edge");
          }
          occ::handle<Geom2d_TrimmedCurve> tCd = occ::down_cast<Geom2d_TrimmedCurve>(Cd);
          if (!tCd.IsNull())
          {
            Cd = tCd->BasisCurve();
          }
          gp_Pnt2d                      P2d = (FirstToPar) ? Hc->Value(first) : Hc->Value(last);
          Geom2dAPI_ProjectPointOnCurve Projector(P2d, Cd);
          double                        par  = Projector.LowerDistanceParameter();
          int                           Ideg = DStr.AddShape(Edeg);
          // clang-format off
          TopAbs_Orientation ori = (par < fd)? TopAbs_FORWARD : TopAbs_REVERSED; //if par<fd => par>ld
          // clang-format on
          Interfp1 = ChFi3d_FilPointInDS(ori, Ideg, indvertex, par, true);
          DStr.ChangeShapeInterferences(Ideg).Append(Interfp1);
        }
      }
    }
    /////////////////////////////////////////////
    stripe->ChangePCurve(isfirst) = Ps;
    stripe->SetCurve(ICurve, isfirst);
    stripe->SetParameters(isfirst, Udeb, Ufin);
  }
  else
  {
    // curves curv1 are curv2 stored in the DS
    // these curves will not be reconstructed by FILDS as
    // one places stripe->InDS(isfirst);

    // interferences of curv1 and curv2 on Fv
    ComputeCurve2d(curv1, Fv, c2d1);
    occ::handle<TopOpeBRepDS_SurfaceCurveInterference> InterFv;
    InterFv = ChFi3d_FilCurveInDS(Icurv1, IShape, c2d1, Et);
    DStr.ChangeShapeInterferences(IShape).Append(InterFv);
    ComputeCurve2d(curv2, Fv, c2d2);
    InterFv = ChFi3d_FilCurveInDS(Icurv2, IShape, c2d2, Et);
    DStr.ChangeShapeInterferences(IShape).Append(InterFv);
    // interferences of curv1 and curv2 on Isurf
    if (Fd->Orientation() == Fv.Orientation())
    {
      Et = TopAbs::Reverse(Et);
    }
    c2d1    = new Geom2d_TrimmedCurve(Ps, Udeb, par2);
    InterFv = ChFi3d_FilCurveInDS(Icurv1, Isurf, c2d1, Et);
    DStr.ChangeSurfaceInterferences(Isurf).Append(InterFv);
    c2d2    = new Geom2d_TrimmedCurve(Ps, par2, Ufin);
    InterFv = ChFi3d_FilCurveInDS(Icurv2, Isurf, c2d2, Et);
    DStr.ChangeSurfaceInterferences(Isurf).Append(InterFv);

    // limitation of the sewing edge
    int                                              Iarc = DStr.AddShape(edgecouture);
    occ::handle<TopOpeBRepDS_CurvePointInterference> Interfedge;
    TopAbs_Orientation                               ori;
    TopoDS_Vertex                                    Vdeb, Vfin;
    Vdeb = TopExp::FirstVertex(edgecouture);
    Vfin = TopExp::LastVertex(edgecouture);
    double pard, parf;
    pard = BRep_Tool::Parameter(Vdeb, edgecouture);
    parf = BRep_Tool::Parameter(Vfin, edgecouture);
    if (std::abs(par1 - pard) < std::abs(parf - par1))
    {
      ori = TopAbs_FORWARD;
    }
    else
    {
      ori = TopAbs_REVERSED;
    }
    Interfedge = ChFi3d_FilPointInDS(ori, Iarc, indpt, par1);
    DStr.ChangeShapeInterferences(Iarc).Append(Interfedge);

    // creation of CurveInterferences from Icurv1 and Icurv2
    stripe->InDS(isfirst);
    int                                              ind1 = stripe->IndexPoint(isfirst, 1);
    int                                              ind2 = stripe->IndexPoint(isfirst, 2);
    occ::handle<TopOpeBRepDS_CurvePointInterference> interfprol =
      ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv1, ind1, Udeb);
    DStr.ChangeCurveInterferences(Icurv1).Append(interfprol);
    interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv1, indpt, par2);
    DStr.ChangeCurveInterferences(Icurv1).Append(interfprol);
    interfprol = ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv2, indpt, par2);
    DStr.ChangeCurveInterferences(Icurv2).Append(interfprol);
    interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv2, ind2, Ufin);
    DStr.ChangeCurveInterferences(Icurv2).Append(interfprol);
  }

  ChFi3d_EnlargeBox(HBs, Pc, Udeb, Ufin, box1, box2);

  if (onsame && inters)
  {
// VARIANT 1:
// A small missing end of curve is added for the extension
// of the face at end and the limitation of the opposing face.

//   VARIANT 2 : extend Arcprol, not create new small edge
//   To do: modify for intcouture
#define VARIANT1

    // First of all the points are cut with the edge of the spine.
    int                IArcspine = DStr.AddShape(Arcspine);
    int                IVtx      = DStr.AddShape(Vtx);
    TopAbs_Orientation OVtx      = TopAbs_FORWARD;
    for (ex.Init(Arcspine.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); ex.More(); ex.Next())
    {
      if (Vtx.IsSame(ex.Current()))
      {
        OVtx = ex.Current().Orientation();
        break;
      }
    }
    OVtx                                                    = TopAbs::Reverse(OVtx);
    double                                           parVtx = BRep_Tool::Parameter(Vtx, Arcspine);
    occ::handle<TopOpeBRepDS_CurvePointInterference> interfv =
      ChFi3d_FilVertexInDS(OVtx, IArcspine, IVtx, parVtx);
    DStr.ChangeShapeInterferences(IArcspine).Append(interfv);

    // Now the missing curves are constructed.
    TopoDS_Vertex V2;
    for (ex.Init(Arcprol.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); ex.More(); ex.Next())
    {
      if (Vtx.IsSame(ex.Current()))
      {
        OVtx = ex.Current().Orientation();
      }
      else
      {
        V2 = TopoDS::Vertex(ex.Current());
      }
    }

    occ::handle<Geom2d_Curve> Hc;
#ifdef VARIANT1
    parVtx = BRep_Tool::Parameter(Vtx, Arcprol);
#else
    parVtx = BRep_Tool::Parameter(V2, Arcprol);
#endif
    const ChFiDS_FaceInterference& Fiop = Fd->Interference(IFopArc);
    gp_Pnt2d                       pop1, pop2, pv1, pv2;
    Hc = BRep_Tool::CurveOnSurface(Arcprol, Fop, Ubid, Ubid);
    if (Hc.IsNull())
    {
      throw Standard_ConstructionError("Failed to get p-curve of edge");
    }
    pop1 = Hc->Value(parVtx);
    pop2 = Fiop.PCurveOnFace()->Value(Fiop.Parameter(isfirst));
    // the end of the edge on Fop taken on the turn of the period the line of contact ends on: on a round face over
    // more than a period the vertex stands at u 0 and at 2 pi, and the piece added from u 0 left a ring of the wall
    // under the rounding in the face (31.42 mm^2 too much at R1 on a boss R5)
    ChFi3d_Recale(Bop, pop1, pop2, false);
    Hc   = BRep_Tool::CurveOnSurface(Arcprol, Fv, Ubid, Ubid);
    if (Hc.IsNull())
    {
      throw Standard_ConstructionError("Failed to get p-curve of edge");
    }
    pv1 = Hc->Value(parVtx);
    pv2 = p2dbout;
    ChFi3d_Recale(Bs, pv1, pv2, true);
    NCollection_Array1<double> Pardeb(1, 4), Parfin(1, 4);
    Pardeb(1) = pop1.X();
    Pardeb(2) = pop1.Y();
    Pardeb(3) = pv1.X();
    Pardeb(4) = pv1.Y();
    Parfin(1) = pop2.X();
    Parfin(2) = pop2.Y();
    Parfin(3) = pv2.X();
    Parfin(4) = pv2.Y();
    double uu1, uu2, vv1, vv2;
    ChFi3d_Boite(pv1, pv2, uu1, uu2, vv1, vv2);
    ChFi3d_BoundFac(Bs, uu1, uu2, vv1, vv2);
    ChFi3d_Boite(pop1, pop2, uu1, uu2, vv1, vv2);
    ChFi3d_BoundFac(Bop, uu1, uu2, vv1, vv2);

    occ::handle<Geom_Curve>   zob3d;
    occ::handle<Geom2d_Curve> zob2dop, zob2dv;
    // double tolreached;
    if (!ChFi3d_ComputeCurves(HBop,
                              HBs,
                              Pardeb,
                              Parfin,
                              zob3d,
                              zob2dop,
                              zob2dv,
                              tolapp3d,
                              tol2d,
                              tolreached))
    {
      throw Standard_Failure("OneCorner : echec calcul intersection");
    }

    Udeb = zob3d->FirstParameter();
    Ufin = zob3d->LastParameter();
    TopOpeBRepDS_Curve Zob(zob3d, tolreached);
    int                IZob = DStr.AddCurve(Zob);

    // it is determined if Fop has an edge of sewing
    // it is determined if the curve has an intersection with the edge of sewing

    // TopoDS_Edge edgecouture;
    // bool couture;
    ChFi3d_Couture(Fop, couture, edgecouture);

    if (couture && !BRep_Tool::Degenerated(edgecouture))
    {
      BRepLib_MakeEdge  Bedge(zob3d);
      TopoDS_Edge       edg = Bedge.Edge();
      BRepExtrema_ExtCC extCC(edgecouture, edg);
      // a curve along the seam does not cross it: its extrema are parallel and hold no points (the
      // seam of the round face at the vertex of the root, the curve of the corner laid along it,
      // threw NCollection_Sequence::Value)
      if (extCC.IsDone() && !extCC.IsParallel() && extCC.NbExt() != 0)
      {
        for (int i = 1; i <= extCC.NbExt() && !intcouture; i++)
        {
          // a meeting at an end of the curve, within the tolerance of the point of the cut, is no
          // crossing of the seam: the curve only touches it there, and a cut there leaves a piece
          // of no length (Geom_TrimmedCurve U1 == U2; a corner of a boss on the round corner of a
          // plate, the seam of the round face at -pi/2 where the curve on it ends)
          if (extCC.SquareDistance(i) <= 1.e-8
              && extCC.PointOnE2(i).Distance(zob3d->Value(Udeb)) > 1.e-4
              && extCC.PointOnE2(i).Distance(zob3d->Value(Ufin)) > 1.e-4)
          {
            par1                  = extCC.ParameterOnE1(i);
            par2                  = extCC.ParameterOnE2(i);
            gp_Pnt             P1 = extCC.PointOnE1(i);
            TopOpeBRepDS_Point tpoint(P1, 1.e-4);
            indpt      = DStr.AddPoint(tpoint);
            intcouture = true;
            curv1      = new Geom_TrimmedCurve(zob3d, Udeb, par2);
            curv2      = new Geom_TrimmedCurve(zob3d, par2, Ufin);
            TopOpeBRepDS_Curve tcurv1(curv1, tolreached);
            TopOpeBRepDS_Curve tcurv2(curv2, tolreached);
            Icurv1 = DStr.AddCurve(tcurv1);
            Icurv2 = DStr.AddCurve(tcurv2);
          }
        }
      }
    }
    // a curve laid along the seam of Fop from the vertex bounds Fop from the side of the edge it
    // carries on, not from the side the line of contact ends on: a boss whose seam stands over the
    // side of a plate, its foot rounded up to that side
    double     aSeamEnd = 0.0;
    const bool isAlongSeam =
      !intcouture && couture && !BRep_Tool::Degenerated(edgecouture)
      && ChFi3d_LiesOnEdgeFrom(zob3d, edgecouture, Vtx, tolreached, aSeamEnd);
    if (isAlongSeam)
    {
      const occ::handle<Geom2d_Curve> aCarried =
        BRep_Tool::CurveOnSurface(TopoDS::Edge(Arcprol.Oriented(OArcprolop)), Fop, Ubid, Vbid);
      if (!aCarried.IsNull())
      {
        const gp_Vec2d aTurn(zob2dop->Value(Udeb), aCarried->Value(parVtx));
        zob2dop = occ::down_cast<Geom2d_Curve>(zob2dop->Translated(aTurn));
      }
    }
    if (intcouture)
    {

      // interference of curv1 and curv2 on Ishape
      Et = TopAbs::Reverse(TopAbs::Compose(OVtx, OArcprolv));
      // both pieces are the curve over their own range, and so are their traces on Fv
      occ::handle<TopOpeBRepDS_SurfaceCurveInterference> InterFv =
        ChFi3d_FilCurveInDS(Icurv1, IShape, zob2dv, Et);
      DStr.ChangeShapeInterferences(IShape).Append(InterFv);
      InterFv = ChFi3d_FilCurveInDS(Icurv2, IShape, zob2dv, Et);
      DStr.ChangeShapeInterferences(IShape).Append(InterFv);

      // limitation of the sewing edge
      int                                              Iarc = DStr.AddShape(edgecouture);
      occ::handle<TopOpeBRepDS_CurvePointInterference> Interfedge;
      TopAbs_Orientation                               ori;
      TopoDS_Vertex                                    Vdeb, Vfin;
      Vdeb = TopExp::FirstVertex(edgecouture);
      Vfin = TopExp::LastVertex(edgecouture);
      double pard, parf;
      pard = BRep_Tool::Parameter(Vdeb, edgecouture);
      parf = BRep_Tool::Parameter(Vfin, edgecouture);
      if (std::abs(par1 - pard) < std::abs(parf - par1))
      {
        ori = TopAbs_REVERSED;
      }
      else
      {
        ori = TopAbs_FORWARD;
      }
      Interfedge = ChFi3d_FilPointInDS(ori, Iarc, indpt, par1);
      DStr.ChangeShapeInterferences(Iarc).Append(Interfedge);

      //  interference of curv1 and curv2 on Iop
      int Iop = DStr.AddShape(Fop);
      Et      = TopAbs::Reverse(TopAbs::Compose(OVtx, OArcprolop));
      occ::handle<TopOpeBRepDS_SurfaceCurveInterference> Interfop;
      ComputeCurve2d(curv1, Fop, c2d1);
      Interfop = ChFi3d_FilCurveInDS(Icurv1, Iop, c2d1, Et);
      DStr.ChangeShapeInterferences(Iop).Append(Interfop);
      ComputeCurve2d(curv2, Fop, c2d2);
      Interfop = ChFi3d_FilCurveInDS(Icurv2, Iop, c2d2, Et);
      DStr.ChangeShapeInterferences(Iop).Append(Interfop);
      occ::handle<TopOpeBRepDS_CurvePointInterference> interfprol =
        ChFi3d_FilVertexInDS(TopAbs_FORWARD, Icurv1, IVtx, Udeb);
      DStr.ChangeCurveInterferences(Icurv1).Append(interfprol);
      interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv1, indpt, par2);
      DStr.ChangeCurveInterferences(Icurv1).Append(interfprol);
      int icc    = stripe->IndexPoint(isfirst, IFopArc);
      interfprol = ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv2, indpt, par2);
      DStr.ChangeCurveInterferences(Icurv2).Append(interfprol);
      interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv2, icc, Ufin);
      DStr.ChangeCurveInterferences(Icurv2).Append(interfprol);
    }
    else
    {
      Et = TopAbs::Reverse(TopAbs::Compose(OVtx, OArcprolv));
      occ::handle<TopOpeBRepDS_SurfaceCurveInterference> InterFv =
        ChFi3d_FilCurveInDS(IZob, IShape, zob2dv, Et);
      DStr.ChangeShapeInterferences(IShape).Append(InterFv);
      Et = TopAbs::Reverse(TopAbs::Compose(OVtx, OArcprolop));
      int                                                Iop = DStr.AddShape(Fop);
      occ::handle<TopOpeBRepDS_SurfaceCurveInterference> Interfop =
        ChFi3d_FilCurveInDS(IZob, Iop, zob2dop, Et);
      DStr.ChangeShapeInterferences(Iop).Append(Interfop);
      occ::handle<TopOpeBRepDS_CurvePointInterference> interfprol;
#ifdef VARIANT1
      interfprol = ChFi3d_FilVertexInDS(TopAbs_FORWARD, IZob, IVtx, Udeb);
#else
      {
        int IV2    = DStr.AddShape(V2); // VARIANT 2
        interfprol = ChFi3d_FilVertexInDS(TopAbs_FORWARD, IZob, IV2, Udeb);
      }
#endif
      DStr.ChangeCurveInterferences(IZob).Append(interfprol);
      int icc    = stripe->IndexPoint(isfirst, IFopArc);
      interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, IZob, icc, Ufin);
      DStr.ChangeCurveInterferences(IZob).Append(interfprol);
      // the curve laid along the seam of Fop from the vertex: the seam begins at its end
      if (isAlongSeam)
      {
        const bool isFromFirst = TopExp::FirstVertex(edgecouture).IsSame(Vtx);
        const int  aSeam       = DStr.AddShape(edgecouture);
        DStr.ChangeShapeInterferences(aSeam).Append(
          ChFi3d_FilPointInDS(isFromFirst ? TopAbs_FORWARD : TopAbs_REVERSED,
                              aSeam,
                              icc,
                              aSeamEnd));
      }
#ifdef VARIANT1
      {
        if (IFopArc == 1)
        {
          box1.Add(zob3d->Value(Ufin));
        }
        else
        {
          box2.Add(zob3d->Value(Ufin));
        }
      }
#else
      {
        // cut off existing Arcprol
        int iArcprol = DStr.AddShape(Arcprol);
        interfprol   = ChFi3d_FilPointInDS(OVtx, iArcprol, icc, Udeb);
        DStr.ChangeShapeInterferences(Arcprol).Append(interfprol);
      }
#endif
    }
  }
  ChFi3d_EnlargeBox(DStr, stripe, Fd, box1, box2, isfirst);
  if (CV1.IsOnArc())
  {
    ChFi3d_EnlargeBox(CV1.Arc(), myEFMap(CV1.Arc()), CV1.ParameterOnArc(), box1);
  }
  if (CV2.IsOnArc())
  {
    ChFi3d_EnlargeBox(CV2.Arc(), myEFMap(CV2.Arc()), CV2.ParameterOnArc(), box2);
  }
  if (!CV1.IsVertex())
  {
    ChFi3d_SetPointTolerance(DStr, box1, stripe->IndexPoint(isfirst, 1));
  }
  if (!CV2.IsVertex())
  {
    ChFi3d_SetPointTolerance(DStr, box2, stripe->IndexPoint(isfirst, 2));
  }

#ifdef OCCT_DEBUG
  ChFi3d_ResultChron(ch, t_sameinter); // result perf condition if (same &&inter)
#endif
}

//=======================================================================
// function : cherche_face
// purpose  : find face F belonging to the map, different from faces
//           F1  F2 F3 and containing edge E
//=======================================================================

static void cherche_face(const NCollection_List<TopoDS_Shape>& map,
                         const TopoDS_Edge&                    E,
                         const TopoDS_Face&                    F1,
                         const TopoDS_Face&                    F2,
                         const TopoDS_Face&                    F3,
                         TopoDS_Face&                          F)
{
  TopoDS_Face                              Fcur;
  bool                                     trouve = false;
  NCollection_List<TopoDS_Shape>::Iterator It;
  int                                      ie;
  for (It.Initialize(map); It.More() && !trouve; It.Next())
  {
    Fcur = TopoDS::Face(It.Value());
    if (!Fcur.IsSame(F1) && !Fcur.IsSame(F2) && !Fcur.IsSame(F3))
    {
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapE;
      TopExp::MapShapes(Fcur, TopAbs_EDGE, MapE);
      for (ie = 1; ie <= MapE.Extent() && !trouve; ie++)
      {
        TopoDS_Shape aLocalShape = TopoDS_Shape(MapE(ie));
        if (E.IsSame(TopoDS::Edge(aLocalShape)))
        //            if (E.IsSame(TopoDS::Edge(TopoDS_Shape (MapE(ie)))))
        {
          F      = Fcur;
          trouve = true;
        }
      }
    }
  }
  if (F.IsNull())
  {
    throw Standard_ConstructionError("Failed to find face.");
  }
}

//=======================================================================
// function : cherche_edge1
// purpose  : find common edge between faces F1 and F2
//=======================================================================

static void cherche_edge1(const TopoDS_Face& F1, const TopoDS_Face& F2, TopoDS_Edge& Edge)
{
  int                                                           i, j;
  TopoDS_Edge                                                   Ecur1, Ecur2;
  bool                                                          trouve = false;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapE1, MapE2;
  TopExp::MapShapes(F1, TopAbs_EDGE, MapE1);
  TopExp::MapShapes(F2, TopAbs_EDGE, MapE2);
  for (i = 1; i <= MapE1.Extent() && !trouve; i++)
  {
    TopoDS_Shape aLocalShape = TopoDS_Shape(MapE1(i));
    Ecur1                    = TopoDS::Edge(aLocalShape);
    //	Ecur1=TopoDS::Edge(TopoDS_Shape (MapE1(i)));
    for (j = 1; j <= MapE2.Extent() && !trouve; j++)
    {
      aLocalShape = TopoDS_Shape(MapE2(j));
      Ecur2       = TopoDS::Edge(aLocalShape);
      //	      Ecur2=TopoDS::Edge(TopoDS_Shape (MapE2(j)));
      if (Ecur2.IsSame(Ecur1))
      {
        Edge   = Ecur1;
        trouve = true;
      }
    }
  }
  if (Edge.IsNull())
  {
    throw Standard_ConstructionError("Failed to find edge.");
  }
}

//=======================================================================
// function : containV
// purpose  : return true if vertex V belongs to F1
//=======================================================================

static bool containV(const TopoDS_Face& F1, const TopoDS_Vertex& V)
{
  int                                                           i;
  TopoDS_Vertex                                                 Vcur;
  bool                                                          trouve  = false;
  bool                                                          contain = false;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapV;
  TopExp::MapShapes(F1, TopAbs_VERTEX, MapV);
  for (i = 1; i <= MapV.Extent() && !trouve; i++)
  {
    TopoDS_Shape aLocalShape = TopoDS_Shape(MapV(i));
    Vcur                     = TopoDS::Vertex(aLocalShape);
    //	Vcur=TopoDS::Vertex(TopoDS_Shape (MapV(i)));
    if (Vcur.IsSame(V))
    {
      contain = true;
      trouve  = true;
    }
  }
  return contain;
}

//=======================================================================
// function : containE
// purpose  : return true if edge E belongs to F1
//=======================================================================

static bool containE(const TopoDS_Face& F1, const TopoDS_Edge& E)
{
  int                                                           i;
  TopoDS_Edge                                                   Ecur;
  bool                                                          trouve  = false;
  bool                                                          contain = false;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapE;
  TopExp::MapShapes(F1, TopAbs_EDGE, MapE);
  for (i = 1; i <= MapE.Extent() && !trouve; i++)
  {
    TopoDS_Shape aLocalShape = TopoDS_Shape(MapE(i));
    Ecur                     = TopoDS::Edge(aLocalShape);
    //	Ecur=TopoDS::Edge(TopoDS_Shape (MapE(i)));
    if (Ecur.IsSame(E))
    {
      contain = true;
      trouve  = true;
    }
  }
  return contain;
}

//=======================================================================
// function : IsShrink
// purpose  : check if U (if <isU>==True) or V of points of <PC> is within
//           <tol> from <Param>, check points between <Pf> and <Pl>
//=======================================================================

static bool IsShrink(const Geom2dAdaptor_Curve& PC,
                     const double               Pf,
                     const double               Pl,
                     const double               Param,
                     const bool                 isU,
                     const double               tol)
{
  switch (PC.GetType())
  {
    case GeomAbs_Line: {
      gp_Pnt2d P1 = PC.Value(Pf);
      gp_Pnt2d P2 = PC.Value(Pl);
      return std::abs(P1.Coord(isU ? 1 : 2) - Param) <= tol
             && std::abs(P2.Coord(isU ? 1 : 2) - Param) <= tol;
    }
    case GeomAbs_BezierCurve:
    case GeomAbs_BSplineCurve: {
      math_FunctionSample aSample(Pf, Pl, 10);
      int                 i;
      for (i = 1; i <= aSample.NbPoints(); i++)
      {
        gp_Pnt2d P = PC.Value(aSample.GetParameter(i));
        if (std::abs(P.Coord(isU ? 1 : 2) - Param) > tol)
        {
          return false;
        }
      }
      return true;
    }
    default:;
  }
  return false;
}

//=================================================================================================

void ChFi3d_Builder::PerformIntersectionAtEnd(const int Index)
{

  // intersection at end of fillet with at least two faces
  // process the following cases:
  // - top has n (n>3) adjacent edges
  // - top has 3 edges and fillet on one of edges touches
  //   more than one face

#ifdef OCCT_DEBUG
  OSD_Chronometer ch; // init perf
#endif

  TopOpeBRepDS_DataStructure&                            DStr = myDS->ChangeDS();
  const int                                              nn   = 15;
  NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator It;
  It.Initialize(myVDataMap(Index));
  occ::handle<ChFiDS_Stripe>                          stripe = It.Value();
  const occ::handle<ChFiDS_Spine>                     spine  = stripe->Spine();
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& SeqFil =
    stripe->ChangeSetOfSurfData()->ChangeSequence();
  const TopoDS_Vertex& Vtx     = myVDataMap.FindKey(Index);
  int                  sens    = 0, num, num1;
  bool                 couture = false, isfirst;
  // int sense;
  TopoDS_Edge edgelibre1, edgelibre2, EdgeSpine;
  bool        bordlibre;
  // determine the number of faces and edges
  NCollection_Array1<TopoDS_Shape>         tabedg(0, nn);
  TopoDS_Face                              F1, F2;
  int                                      nface = ChFi3d_nbface(myVFMap(Vtx));
  NCollection_List<TopoDS_Shape>::Iterator ItF;
  int                                      nbarete;
  nbarete = ChFi3d_NbNotDegeneratedEdges(Vtx, myVEMap);
  ChFi3d_ChercheBordsLibres(myVEMap, Vtx, bordlibre, edgelibre1, edgelibre2);
  if (bordlibre)
  {
    nbarete = (nbarete - 2) / 2 + 2;
  }
  else
  {
    nbarete = nbarete / 2;
  }
  // it is determined if there is an edge of sewing and it face

  TopoDS_Face facecouture;
  TopoDS_Edge edgecouture;

  bool trouve = false;
  for (ItF.Initialize(myVFMap(Vtx)); ItF.More() && !couture; ItF.Next())
  {
    TopoDS_Face fcur = TopoDS::Face(ItF.Value());
    ChFi3d_CoutureOnVertex(fcur, Vtx, couture, edgecouture);
    if (couture)
    {
      facecouture = fcur;
    }
  }
  // it is determined if one of edges adjacent to the fillet is regular
  bool          reg1, reg2;
  TopoDS_Edge   Ecur, Eadj1, Eadj2;
  TopoDS_Face   Fga, Fdr;
  TopoDS_Vertex Vbid1;
  int           nbsurf, nbedge;
  reg1    = false;
  reg2    = false;
  nbsurf  = SeqFil.Length();
  nbedge  = spine->NbEdges();
  num     = ChFi3d_IndexOfSurfData(Vtx, stripe, sens);
  isfirst = (sens == 1);
  // the surplus past the end taken off first, as PerformOneCorner does: the end judged below, and
  // the end MoreSurfdata reads, is the first piece with a face on both sides
  if (isfirst)
  {
    while (num < SeqFil.Length()
           && (SeqFil.Value(num)->IndexOfS1() == 0 || SeqFil.Value(num)->IndexOfS2() == 0))
    {
      SeqFil.Remove(num);
    }
  }
  else
  {
    while (num > 1 && (SeqFil.Value(num)->IndexOfS1() == 0 || SeqFil.Value(num)->IndexOfS2() == 0))
    {
      SeqFil.Remove(num);
      num--;
    }
  }
  nbsurf = SeqFil.Length();
  ChFiDS_State state;
  if (isfirst)
  {
    EdgeSpine = spine->Edges(1);
    num1      = num + 1;
    state     = spine->FirstStatus();
  }
  else
  {
    EdgeSpine = spine->Edges(nbedge);
    num1      = num - 1;
    state     = spine->LastStatus();
  }
  if (nbsurf != nbedge && nbsurf != 1)
  {
    ChFi3d_edge_common_faces(myEFMap(EdgeSpine), F1, F2);
    if (F1.IsSame(facecouture))
    {
      Eadj1 = edgecouture;
    }
    else
    {
      ChFi3d_cherche_element(Vtx, EdgeSpine, F1, Eadj1, Vbid1, myFaceTools);
    }
    ChFi3d_edge_common_faces(myEFMap(Eadj1), Fga, Fdr);
    //  Modified by Sergey KHROMOV - Fri Dec 21 17:57:32 2001 Begin
    //  reg1=BRep_Tool::Continuity(Eadj1,Fga,Fdr)!=GeomAbs_C0;
    reg1 = ChFi3d::IsTangentFaces(Eadj1, Fga, Fdr);
    //  Modified by Sergey KHROMOV - Fri Dec 21 17:57:33 2001 End
    if (F2.IsSame(facecouture))
    {
      Eadj2 = edgecouture;
    }
    else
    {
      ChFi3d_cherche_element(Vtx, EdgeSpine, F2, Eadj2, Vbid1, myFaceTools);
    }
    ChFi3d_edge_common_faces(myEFMap(Eadj2), Fga, Fdr);
    //  Modified by Sergey KHROMOV - Fri Dec 21 17:58:22 2001 Begin
    //  reg2=BRep_Tool::Continuity(Eadj2,Fga,Fdr)!=GeomAbs_C0;
    reg2 = ChFi3d::IsTangentFaces(Eadj2, Fga, Fdr);
    //  Modified by Sergey KHROMOV - Fri Dec 21 17:58:24 2001 End

    // two faces common to the edge are found
    if (reg1 || reg2)
    {
      bool               compoint1 = false;
      bool               compoint2 = false;
      ChFiDS_CommonPoint cp1, cp2;
      cp1 = SeqFil(num1)->ChangeVertex(isfirst, 1);
      cp2 = SeqFil(num1)->ChangeVertex(isfirst, 2);
      if (cp1.IsOnArc())
      {
        if (cp1.Arc().IsSame(Eadj1) || cp1.Arc().IsSame(Eadj2))
        {
          compoint1 = true;
        }
      }
      if (cp2.IsOnArc())
      {
        if (cp2.Arc().IsSame(Eadj1) || cp2.Arc().IsSame(Eadj2))
        {
          compoint2 = true;
        }
      }
      if (compoint1 && compoint2)
      {
        SeqFil.Remove(num);
        num = ChFi3d_IndexOfSurfData(Vtx, stripe, sens);
        if (isfirst)
        {
          num1 = num + 1;
        }
        else
        {
          num1 = num - 1;
        }
        reg1 = false;
        reg2 = false;
      }
    }
  }
  // there is only one face at end if FindFace is true and if the face
  // is not the face with sewing edge
  TopoDS_Face                  face;
  occ::handle<ChFiDS_SurfData> Fd        = SeqFil.ChangeValue(num);
  ChFiDS_CommonPoint&          CV1       = Fd->ChangeVertex(isfirst, 1);
  ChFiDS_CommonPoint&          CV2       = Fd->ChangeVertex(isfirst, 2);
  bool                         onecorner = false;
  if (FindFace(Vtx, CV1, CV2, face))
  {
    if (!couture)
    {
      onecorner = true;
    }
    else if (!face.IsSame(facecouture))
    {
      onecorner = true;
    }
  }
  if (onecorner)
  {
    if (ChFi3d_Builder::MoreSurfdata(Index))
    {
      ChFi3d_Builder::PerformMoreSurfdata(Index);
      return;
    }
  }
  if (!onecorner && (reg1 || reg2) && !couture && state != ChFiDS_OnSame)
  {
    PerformMoreThreeCorner(Index, 1);
    return;
  }
  occ::handle<GeomAdaptor_Surface> HGs = ChFi3d_BoundSurf(DStr, Fd, 1, 2);
  ChFiDS_FaceInterference          Fi1 = Fd->InterferenceOnS1();
  ChFiDS_FaceInterference          Fi2 = Fd->InterferenceOnS2();
  GeomAdaptor_Surface&             Gs  = *HGs;
  occ::handle<BRepAdaptor_Surface> HBs = new BRepAdaptor_Surface();
  BRepAdaptor_Surface&             Bs  = *HBs;
  occ::handle<Geom_Curve>          Cc;
  occ::handle<Geom2d_Curve>        Pc, Ps;
  double                           Ubid, Vbid;
  TopAbs_Orientation               orsurfdata;
  orsurfdata                             = Fd->Orientation();
  int                          IsurfPrev = 0, Isurf = Fd->Surf();
  occ::handle<ChFiDS_SurfData> SDprev;
  if (num1 > 0 && num1 <= SeqFil.Length())
  {
    SDprev    = SeqFil(num1);
    IsurfPrev = SDprev->Surf();
  }
  // calculate the orientation of curves at end

  double             tolpt = 1.e-4;
  double             tolreached;
  TopAbs_Orientation orcourbe, orface, orien;

  stripe->SetIndexPoint(ChFi3d_IndexPointInDS(CV1, DStr), isfirst, 1);
  stripe->SetIndexPoint(ChFi3d_IndexPointInDS(CV2, DStr), isfirst, 2);

  //  gp_Pnt p3d;
  //  gp_Pnt2d p2d;
  double             dist;
  int                Ishape1 = Fd->IndexOfS1();
  TopAbs_Orientation trafil1 = TopAbs_FORWARD;
  if (Ishape1 != 0)
  {
    if (Ishape1 > 0)
    {
      trafil1 = DStr.Shape(Ishape1).Orientation();
    }
#ifdef OCCT_DEBUG
    else
    {
      std::cout << "erreur" << std::endl;
    }
#endif
    trafil1 = TopAbs::Compose(trafil1, Fd->Orientation());

    trafil1 = TopAbs::Compose(TopAbs::Reverse(Fi1.Transition()), trafil1);
  }
#ifdef OCCT_DEBUG
  else
    std::cout << "erreur" << std::endl;
#endif
  // eap, Apr 22 2002, occ 293
  //   Fi1.PCurveOnFace()->D0(Fi1.LastParameter(),p2d);
  //   const occ::handle<Geom_Surface> Stemp =
  //     BRep_Tool::Surface(TopoDS::Face(DStr.Shape(Ishape1)));
  //   Stemp ->D0(p2d.X(),p2d.Y(),p3d);
  //   dist=p3d.Distance(CV1.Point());
  //   if (dist<tolpt) orcourbe=trafil1;
  //   else            orcourbe=TopAbs::Reverse(trafil1);
  if (!isfirst)
  {
    orcourbe = trafil1;
  }
  else
  {
    orcourbe = TopAbs::Reverse(trafil1);
  }

  // eap, Apr 22 2002, occ 293
  // variables to show OnSame situation
  bool isOnSame1, isOnSame2;
  // In OnSame situation, the case of degenerated FaceInterference curve
  // is probable when a corner cuts the ChFi3d earlier built on OnSame edge.
  // In such a case, chamfer face can partially shrink to a line and we need
  // to cut off that shrinked part
  // If <isOnSame1>, FaceInterference with F2 can be degenerated
  bool checkShrink, isShrink, isUShrink;
  isShrink = isUShrink = isOnSame1 = isOnSame2 = false;
  double   checkShrParam = 0., prevSDParam = 0.;
  gp_Pnt2d midP2d;
  int      midIpoint = 0;

  // find Fi1,Fi2 lengths used to extend ChFi surface
  // and by the way define necessity to check shrink
  gp_Pnt2d P2d1 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(isfirst));
  gp_Pnt2d P2d2 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(!isfirst));
  gp_Pnt   aP1, aP2;
  HGs->D0(P2d1.X(), P2d1.Y(), aP1);
  HGs->D0(P2d2.X(), P2d2.Y(), aP2);
  double Fi1Length = aP1.Distance(aP2);
  //  double eps = Precision::Confusion();
  checkShrink = (Fi1Length <= Precision::Confusion());

  gp_Pnt2d P2d3 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(isfirst));
  gp_Pnt2d P2d4 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(!isfirst));
  HGs->D0(P2d3.X(), P2d3.Y(), aP1);
  HGs->D0(P2d4.X(), P2d4.Y(), aP2);
  double Fi2Length = aP1.Distance(aP2);
  checkShrink      = checkShrink || (Fi2Length <= Precision::Confusion());

  if (checkShrink)
  {
    if (std::abs(P2d2.Y() - P2d4.Y()) <= Precision::PConfusion())
    {
      isUShrink     = false;
      checkShrParam = P2d2.Y();
    }
    else if (std::abs(P2d2.X() - P2d4.X()) <= Precision::PConfusion())
    {
      isUShrink     = true;
      checkShrParam = P2d2.X();
    }
    else
    {
      checkShrink = false;
    }
  }

  /***********************************************************************/
  //  find faces intersecting with the fillet and edges limiting intersections
  //  nbface is the nb of faces intersected, Face[i] contains the faces
  //  to intersect (i=0.. nbface-1). Edge[i] contains edges limiting
  //  the intersections (i=0 ..nbface)
  /**********************************************************************/

  int                                      nb = 1, nbface;
  TopoDS_Edge                              E1, E2, Edge[nn], E, Ei, edgesau;
  TopoDS_Face                              facesau;
  bool                                     oneintersection1 = false;
  bool                                     oneintersection2 = false;
  TopoDS_Face                              Face[nn], F, F3;
  TopoDS_Vertex                            V1, V2, V, Vfin;
  bool                                     findonf1 = false, findonf2 = false;
  NCollection_List<TopoDS_Shape>::Iterator It3;
  F1 = TopoDS::Face(DStr.Shape(Fd->IndexOfS1()));
  F2 = TopoDS::Face(DStr.Shape(Fd->IndexOfS2()));
  F3 = F1;
  if (couture || bordlibre)
  {
    nface = nface + 1;
  }
  if (nface == 3)
  {
    nbface = 2;
  }
  else
  {
    nbface = nface - 2;
  }
  // the side whose end is found below on the edge of the vertex (IntersUpdateOnSame), 0 for none:
  // of a vertex of three edges, two of them on the same side of the third
  int anOnSame = 0;
  if (nface == 3 && state == ChFiDS_OnSame)
  {
    TopoDS_Edge threeE[3];
    ChFi3d_cherche_element(Vtx, EdgeSpine, F1, threeE[0], V2, myFaceTools);
    ChFi3d_cherche_element(Vtx, EdgeSpine, F2, threeE[1], V2, myFaceTools);
    threeE[2] = EdgeSpine;
    anOnSame  = ChFi3d_EdgeState(threeE, myEFMap, &myFaceTools) == ChFiDS_OnSame ? 1 : 2;
    if (anOnSame == 1)
    {
      Edge[0] = threeE[0];
    }
  }
  // that side needs no point on an arc: the contact of a rounding of an arc is a circle that may
  // lie inside its face whole, where that of a straight edge always leaves it. An arc R10 rounded
  // R2 past the rounding R2 of the edge before it: the circle R8 is inside its face
  if ((!CV1.IsOnArc() && anOnSame != 1) || (!CV2.IsOnArc() && anOnSame != 2))
  {
    PerformMoreThreeCorner(Index, 1);
    return;
  }

  const TopoDS_Edge anOnSameEdge = Edge[0];
  Edge[0]                        = CV1.IsOnArc() ? CV1.Arc() : TopoDS_Edge();
  Edge[nbface]                   = CV2.IsOnArc() ? CV2.Arc() : TopoDS_Edge();
  tabedg.SetValue(0, Edge[0]);
  tabedg.SetValue(nbface, Edge[nbface]);
  // processing of a fillet arriving on a vertex
  // edge contained in CV.Arc is not inevitably good
  // the edge concerned by the intersection is found

  double dist1, dist2;
  // the side ended on the edge of the vertex may stand on a vertex and on no arc
  if (CV1.IsVertex() && !Edge[0].IsNull())
  {
    trouve               = false;
    /*TopoDS_Vertex */ V = CV1.Vertex();
    for (It3.Initialize(myVEMap(V)); It3.More() && !trouve; It3.Next())
    {
      E = TopoDS::Edge(It3.Value());
      if (!E.IsSame(Edge[0]) && (containE(F1, E)))
      {
        trouve = true;
      }
    }
    TopoDS_Vertex Vt, V3, V4;
    V1 = TopExp::FirstVertex(Edge[0]);
    V2 = TopExp::LastVertex(Edge[0]);
    if (V.IsSame(V1))
    {
      Vt = V2;
    }
    else
    {
      Vt = V1;
    }
    dist1 = (BRep_Tool::Pnt(Vt)).Distance(BRep_Tool::Pnt(Vtx));
    V3    = TopExp::FirstVertex(E);
    V4    = TopExp::LastVertex(E);
    if (V.IsSame(V3))
    {
      Vt = V4;
    }
    else
    {
      Vt = V3;
    }
    dist2 = (BRep_Tool::Pnt(Vt)).Distance(BRep_Tool::Pnt(Vtx));
    if (dist2 < dist1)
    {
      Edge[0] = E;
      TopAbs_Orientation ori;
      if (V2.IsSame(V3) || V1.IsSame(V4))
      {
        ori = CV1.TransitionOnArc();
      }
      else
      {
        ori = TopAbs::Reverse(CV1.TransitionOnArc());
      }
      double par = BRep_Tool::Parameter(V, Edge[0]);
      double tol = CV1.Tolerance();
      CV1.SetArc(tol, Edge[0], par, ori);
    }
  }

  if (CV2.IsVertex() && !Edge[2].IsNull())
  {
    trouve              = false;
    /*TopoDS_Vertex*/ V = CV2.Vertex();
    for (It3.Initialize(myVEMap(V)); It3.More() && !trouve; It3.Next())
    {
      E = TopoDS::Edge(It3.Value());
      if (!E.IsSame(Edge[2]) && (containE(F2, E)))
      {
        trouve = true;
      }
    }
    TopoDS_Vertex Vt, V3, V4;
    V1 = TopExp::FirstVertex(Edge[2]);
    V2 = TopExp::LastVertex(Edge[2]);
    if (V.IsSame(V1))
    {
      Vt = V2;
    }
    else
    {
      Vt = V1;
    }
    dist1 = (BRep_Tool::Pnt(Vt)).Distance(BRep_Tool::Pnt(Vtx));
    V3    = TopExp::FirstVertex(E);
    V4    = TopExp::LastVertex(E);
    if (V.IsSame(V3))
    {
      Vt = V4;
    }
    else
    {
      Vt = V3;
    }
    dist2 = (BRep_Tool::Pnt(Vt)).Distance(BRep_Tool::Pnt(Vtx));
    if (dist2 < dist1)
    {
      Edge[2] = E;
      TopAbs_Orientation ori;
      if (V2.IsSame(V3) || V1.IsSame(V4))
      {
        ori = CV2.TransitionOnArc();
      }
      else
      {
        ori = TopAbs::Reverse(CV2.TransitionOnArc());
      }
      double par = BRep_Tool::Parameter(V, Edge[2]);
      double tol = CV2.Tolerance();
      CV2.SetArc(tol, Edge[2], par, ori);
    }
  }
  if (!onecorner)
  {
    // If there is a regular edge, the faces adjacent to it
    // are not in Fd->IndexOfS1 or Fd->IndexOfS2

    //     TopoDS_Face Find1 ,Find2;
    //     if (isfirst)
    //       edge=stripe->Spine()->Edges(1);
    //     else  edge=stripe->Spine()->Edges(stripe->Spine()->NbEdges());
    //     It3.Initialize(myEFMap(edge));
    //     Find1=TopoDS::Face(It3.Value());
    //     trouve=false;
    //     for (It3.Initialize(myEFMap(edge));It3.More()&&!trouve;It3.Next()) {
    //       F=TopoDS::Face (It3.Value());
    //       if (!F.IsSame(Find1)) {
    // 	Find2=F;trouve=true;
    //       }
    //     }

    // if nface =3 there is a top with 3 edges and a fillet
    // and their common points are on different faces
    // otherwise there is a case when a top has more than 3 edges

    if (nface == 3)
    {
      if (CV1.IsVertex())
      {
        findonf1 = true;
      }
      if (CV2.IsVertex())
      {
        findonf2 = true;
      }
      if (!findonf1 && !Edge[0].IsNull())
      {
        NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapV;
        TopExp::MapShapes(Edge[0], TopAbs_VERTEX, MapV);
        if (MapV.Extent() == 2)
        {
          if (!MapV(1).IsSame(Vtx) && !MapV(2).IsSame(Vtx))
          {
            findonf1 = true;
          }
        }
      }
      if (!findonf2 && !Edge[2].IsNull())
      {
        NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> MapV;
        TopExp::MapShapes(Edge[2], TopAbs_VERTEX, MapV);
        if (MapV.Extent() == 2)
        {
          if (!MapV(1).IsSame(Vtx) && !MapV(2).IsSame(Vtx))
          {
            findonf2 = true;
          }
        }
      }

      // detect and process OnSame situatuation
      if (anOnSame != 0)
      {
        if (anOnSame == 1)
        {
          isOnSame1 = true;
          nb        = 1;
          Edge[0]   = anOnSameEdge;
          ChFi3d_cherche_face1(myEFMap(Edge[0]), F1, Face[0]);
          if (findonf2)
          {
            findonf1 = true; // not to look for Face[0] again
          }
          else
          {
            Edge[1] = CV2.Arc();
          }
        }
        else
        {
          isOnSame2 = true;
        }
      }

      // findonf1 findonf2 show if F1 and/or F2 are adjacent
      // to many faces at end
      // the faces at end and intersected edges are found

      if (findonf1 && !isOnSame1)
      {
        if (CV1.TransitionOnArc() == TopAbs_FORWARD)
        {
          V1 = TopExp::FirstVertex(CV1.Arc());
        }
        else
        {
          V1 = TopExp::LastVertex(CV1.Arc());
        }
        ChFi3d_cherche_face1(myEFMap(CV1.Arc()), F1, Face[0]);
        nb = 1;
        Ei = Edge[0];
        while (!V1.IsSame(Vtx))
        {
          ChFi3d_cherche_element(V1, Ei, F1, E, V2, myFaceTools);
          V1 = V2;
          Ei = E;
          ChFi3d_cherche_face1(myEFMap(E), F1, Face[nb]);
          cherche_edge1(Face[nb - 1], Face[nb], Edge[nb]);
          nb++;
          if (nb >= nn)
          {
            throw Standard_Failure("IntersectionAtEnd : the max number of faces reached");
          }
        }
        if (!findonf2 && CV2.IsOnArc())
        {
          Edge[nb] = CV2.Arc();
        }
      }
      if (findonf2 && !isOnSame2)
      {
        if (!findonf1)
        {
          nb = 1;
        }
        V1 = Vtx;
        if (CV2.TransitionOnArc() == TopAbs_FORWARD)
        {
          Vfin = TopExp::LastVertex(CV2.Arc());
        }
        else
        {
          Vfin = TopExp::FirstVertex(CV2.Arc());
        }
        if (!findonf1)
        {
          ChFi3d_cherche_face1(myEFMap(CV1.Arc()), F1, Face[nb - 1]);
        }
        ChFi3d_cherche_element(V1, EdgeSpine, F2, E, V2, myFaceTools);
        Ei = E;
        V1 = V2;
        while (!V1.IsSame(Vfin))
        {
          ChFi3d_cherche_element(V1, Ei, F2, E, V2, myFaceTools);
          Ei = E;
          V1 = V2;
          ChFi3d_cherche_face1(myEFMap(E), F2, Face[nb]);
          cherche_edge1(Face[nb - 1], Face[nb], Edge[nb]);
          nb++;
          if (nb >= nn)
          {
            throw Standard_Failure("IntersectionAtEnd : the max number of faces reached");
          }
        }
        Edge[nb] = CV2.Arc();
      }
      if (isOnSame2)
      {
        cherche_edge1(Face[nb - 1], F2, Edge[nb]);
        Face[nb] = F2;
      }

      nbface = nb;
    }

    else
    {

      //  this is the case when a top has more than three edges
      //  the faces and edges concerned are found
      bool /*trouve,*/ possible1, possible2;
      trouve = possible1 = possible2 = false;
      TopExp_Explorer ex;
      nb = 0;
      for (ex.Init(CV1.Arc(), TopAbs_VERTEX); ex.More(); ex.Next())
      {
        if (Vtx.IsSame(ex.Current()))
        {
          possible1 = true;
        }
      }
      for (ex.Init(CV2.Arc(), TopAbs_VERTEX); ex.More(); ex.Next())
      {
        if (Vtx.IsSame(ex.Current()))
        {
          possible2 = true;
        }
      }
      if ((possible1 && possible2) || (!possible1 && !possible2) || (nbarete > 4))
      {
        while (!trouve)
        {
          nb++;
          if (nb >= nn)
          {
            throw Standard_Failure("IntersectionAtEnd : the max number of faces reached");
          }
          if (nb != 1)
          {
            F3 = Face[nb - 2];
          }
          Face[nb - 1] = F3;
          if (CV1.Arc().IsSame(edgelibre1))
          {
            cherche_face(myVFMap(Vtx), edgelibre2, F1, F2, F3, Face[nb - 1]);
          }
          else if (CV1.Arc().IsSame(edgelibre2))
          {
            cherche_face(myVFMap(Vtx), edgelibre1, F1, F2, F3, Face[nb - 1]);
          }
          else
          {
            cherche_face(myVFMap(Vtx), Edge[nb - 1], F1, F2, F3, Face[nb - 1]);
          }
          ChFi3d_cherche_edge(Vtx, tabedg, Face[nb - 1], Edge[nb], V);
          tabedg.SetValue(nb, Edge[nb]);
          if (Edge[nb].IsSame(CV2.Arc()))
          {
            trouve = true;
          }
        }
        nbface = nb;
      }
      else
      {
        IntersectMoreCorner(Index);
        return;
      }
      if (nbarete == 4)
      {
        // if two consecutive edges are G1 there is only one face of intersection
        double        ang1 = 0.0;
        TopoDS_Vertex Vcom;
        trouve = false;
        ChFi3d_cherche_vertex(Edge[0], Edge[1], Vcom, trouve);
        if (Vcom.IsSame(Vtx))
        {
          ang1 = ChFi3d_AngleEdge(Vtx, Edge[0], Edge[1]);
        }
        if (std::abs(ang1 - M_PI) < 0.01)
        {
          oneintersection1 = true;
          facesau          = Face[0];
          edgesau          = Edge[1];
          Face[0]          = Face[1];
          Edge[1]          = Edge[2];
          nbface           = 1;
        }

        if (!oneintersection1)
        {
          trouve = false;
          ChFi3d_cherche_vertex(Edge[1], Edge[2], Vcom, trouve);
          if (Vcom.IsSame(Vtx))
          {
            ang1 = ChFi3d_AngleEdge(Vtx, Edge[1], Edge[2]);
          }
          if (std::abs(ang1 - M_PI) < 0.01)
          {
            oneintersection2 = true;
            facesau          = Face[1];
            edgesau          = Edge[1];
            Edge[1]          = Edge[2];
            nbface           = 1;
          }
        }
      }
      else if (nbarete == 5)
      {
        // pro15368
        //  Modified by Sergey KHROMOV - Fri Dec 21 18:07:43 2001 End
        bool isTangent0 = ChFi3d::IsTangentFaces(Edge[0], F1, Face[0]);
        bool isTangent1 = ChFi3d::IsTangentFaces(Edge[1], Face[0], Face[1]);
        bool isTangent2 = ChFi3d::IsTangentFaces(Edge[2], Face[1], Face[2]);
        if ((isTangent0 || isTangent2) && isTangent1)
        {
          //         GeomAbs_Shape cont0,cont1,cont2;
          //         cont0=BRep_Tool::Continuity(Edge[0],F1,Face[0]);
          //         cont1=BRep_Tool::Continuity(Edge[1],Face[0],Face[1]);
          //         cont2=BRep_Tool::Continuity(Edge[2],Face[1],Face[2]);
          //         if ((cont0!=GeomAbs_C0 || cont2!=GeomAbs_C0) && cont1!=GeomAbs_C0) {
          //  Modified by Sergey KHROMOV - Fri Dec 21 18:07:49 2001 Begin
          facesau          = Face[0];
          edgesau          = Edge[0];
          nbface           = 1;
          Edge[1]          = Edge[3];
          Face[0]          = Face[2];
          oneintersection1 = true;
        }
      }
    }
  }
  else
  {
    nbface  = 1;
    Face[0] = face;
    Edge[1] = Edge[2];
  }

  NCollection_Array1<double> Pardeb(1, 4), Parfin(1, 4);
  gp_Pnt2d                   pfil1, pfac1, pfil2, pfac2, pint, pfildeb;
  occ::handle<Geom2d_Curve>  Hc1, Hc2;
  IntCurveSurface_HInter     inters;
  int                        proledge[nn], prolface[nn + 1]; // last prolface[nn] is for Fd
  int                        shrink[nn];
  TopoDS_Face                faceprol[nn];
  int                        indcurve[nn], indpoint2 = 0, indpoint1 = 0;
  occ::handle<TopOpeBRepDS_CurvePointInterference>   Interfp1, Interfp2, Interfedge[nn];
  occ::handle<TopOpeBRepDS_SurfaceCurveInterference> Interfc, InterfPC[nn], InterfPS[nn];
  double                                             u2, v2, p1, p2, paredge1;
  double                                             paredge2 = 0., tolex = 1.e-4;
  bool                                               extend = false;
  occ::handle<Geom_Surface>                          Sfacemoins1, Sface;
  /***************************************************************************/
  // calculate intersection of the fillet and each face
  // and storage in the DS
  /***************************************************************************/
  for (nb = 1; nb <= nbface; nb++)
  {
    prolface[nb - 1] = 0;
    proledge[nb - 1] = 0;
    shrink[nb - 1]   = 0;
  }
  proledge[nbface] = 0;
  prolface[nn]     = 0;
  if (oneintersection1 || oneintersection2)
  {
    faceprol[1] = facesau;
  }
  if (!isOnSame1 && !isOnSame2)
  {
    checkShrink = false;
  }
  // in OnSame situation we need intersect Fd with Edge[0] or Edge[nbface] as well
  if (isOnSame1)
  {
    nb = 0;
  }
  else
  {
    nb = 1;
  }
  bool intersOnSameFailed = false;
  // the edge of tangency only touches the blend where the face at the end ends it, and the
  // intersection may give another touch alone: an edge tangent to the wall of an arc R10 rounded R4
  // touches the blend at 4.8 and at 11.2 of its length, and only the far one was found
  const auto isOffTheEnd = [&](const TopoDS_Edge& theEdge, const ChFiDS_CommonPoint& theEnd) {
    return !extend
           && BRepAdaptor_Curve(theEdge).Value(paredge2).Distance(theEnd.Point()) > 10 * tolapp3d;
  };

  for (; nb <= nbface; nb++)
  {
    extend = false;
    E2     = Edge[nb];
    if (!nb)
    {
      F = F1;
    }
    else
    {
      F = Face[nb - 1];
      if (!prolface[nb - 1])
      {
        faceprol[nb - 1] = F;
      }
    }

    if (F.IsNull())
    {
      throw Standard_NullObject("IntersectionAtEnd : Trying to intersect with NULL face");
    }

    Sfacemoins1 = BRep_Tool::Surface(F);
    occ::handle<Geom_Curve>   cint;
    occ::handle<Geom2d_Curve> C2dint1, C2dint2, cface, cfacemoins1;

    ///////////////////////////////////////////////////////
    // determine intersections of edges and the fillet
    // to find limitations of intersections face - fillet
    ///////////////////////////////////////////////////////

    if (nb == 1)
    {
      Hc1 = BRep_Tool::CurveOnSurface(Edge[0], Face[0], Ubid, Ubid);
      if (isOnSame1)
      {
        // update interference param on Fi1 and point of CV1
        if (prolface[0])
        {
          Bs.Initialize(faceprol[0], false);
        }
        else
        {
          Bs.Initialize(Face[0], false);
        }
        const occ::handle<Geom_Curve>& c3df = DStr.Curve(Fi1.LineIndex()).Curve();
        double                         Ufi  = Fi2.Parameter(isfirst);
        ChFiDS_FaceInterference&       Fi   = Fd->ChangeInterferenceOnS1();
        if (!IntersUpdateOnSame(HGs,
                                HBs,
                                c3df,
                                F1,
                                Face[0],
                                Edge[0],
                                Vtx,
                                isfirst,
                                10 * tolapp3d, // in
                                Fi,
                                CV1,
                                pfac1,
                                Ufi))
        { // out
          throw Standard_Failure("IntersectionAtEnd: pb intersection Face - Fi");
        }
        Fi1 = Fi;
        if (intersOnSameFailed || isOffTheEnd(Edge[0], CV1))
        { // probable at fillet building
          // look for paredge2
          Geom2dAPI_ProjectPointOnCurve proj;
          if (C2dint2.IsNull())
          {
            proj.Init(pfac1, Hc1);
          }
          else
          {
            proj.Init(pfac1, C2dint2);
          }
          paredge2 = proj.LowerDistanceParameter();
        }
        // update stripe point
        TopOpeBRepDS_Point tpoint(CV1.Point(), tolapp3d);
        indpoint1 = DStr.AddPoint(tpoint);
        stripe->SetIndexPoint(indpoint1, isfirst, 1);
        // reset arc of CV1
        TopoDS_Vertex vert1, vert2;
        TopExp::Vertices(Edge[0], vert1, vert2);
        TopAbs_Orientation arcOri = Vtx.IsSame(vert1) ? TopAbs_FORWARD : TopAbs_REVERSED;
        CV1.SetArc(tolapp3d, Edge[0], paredge2, arcOri);
      }
      else
      {
        if (Hc1.IsNull())
        {
          // curve 2d not found. Sfacemoins1 is extended and projection is done there
          // CV1.Point ()
          ChFi3d_ExtendSurface(Sfacemoins1, prolface[0]);
          if (prolface[0])
          {
            extend = true;
            BRep_Builder BRE;
            double       tol = BRep_Tool::Tolerance(F);
            BRE.MakeFace(faceprol[0], Sfacemoins1, F.Location(), tol);
            if (!isOnSame1)
            {
              GeomAdaptor_Surface Asurf;
              Asurf.Load(Sfacemoins1);
              Extrema_ExtPS ext(CV1.Point(), Asurf, tol, tol, Extrema_ExtFlag_MIN);
              double        uc1, vc1;
              if (ext.IsDone())
              {
                ext.Point(1).Parameter(uc1, vc1);
                pfac1.SetX(uc1);
                pfac1.SetY(vc1);
              }
            }
          }
        }
        else
        {
          pfac1 = Hc1->Value(CV1.ParameterOnArc());
        }
      }
      paredge1 = CV1.ParameterOnArc();
      if (Fi1.LineIndex() != 0)
      {
        pfil1 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(isfirst));
      }
      else
      {
        pfil1 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(!isfirst));
      }
      pfildeb = pfil1;
    }
    else
    {
      pfil1    = pfil2;
      paredge1 = paredge2;
      pfac1    = pint;
    }

    if (nb != nbface || isOnSame2)
    {
      int nbp;

      occ::handle<Geom_Curve> C;
      C                                    = BRep_Tool::Curve(E2, Ubid, Vbid);
      occ::handle<Geom_TrimmedCurve> Ctrim = new Geom_TrimmedCurve(C, Ubid, Vbid);
      double                         Utrim, Vtrim;
      Utrim = Ctrim->BasisCurve()->FirstParameter();
      Vtrim = Ctrim->BasisCurve()->LastParameter();
      if (Ctrim->IsPeriodic())
      {
        if (Ubid > Ctrim->Period())
        {
          Ubid = (Utrim + Vtrim) / 2;
          Vbid = Vtrim;
        }
        else
        {
          Ubid = Utrim;
          Vbid = (Utrim + Vtrim) / 2;
        }
      }
      else
      {
        Ubid = Utrim;
        Vbid = Vtrim;
      }
      occ::handle<GeomAdaptor_Curve> HC  = new GeomAdaptor_Curve(C, Ubid, Vbid);
      GeomAdaptor_Curve&             Cad = *HC;
      inters.Perform(HC, HGs);
      if (!prolface[nn] && (!inters.IsDone() || (inters.NbPoints() == 0)))
      {
        // extend surface of conge
        occ::handle<Geom_BoundedSurface> S1 =
          occ::down_cast<Geom_BoundedSurface>(DStr.Surface(Fd->Surf()).Surface());
        if (!S1.IsNull())
        {
          double length = 0.5 * std::max(Fi1Length, Fi2Length);
          GeomLib::ExtendSurfByLength(S1, length, 1, false, !isfirst);
          prolface[nn] = 1;
          if (!stripe->IsInDS(!isfirst))
          {
            Gs.Load(S1);
            inters.Perform(HC, HGs);
            if (inters.IsDone() && inters.NbPoints() != 0)
            {
              Fd->ChangeSurf(
                DStr.AddSurface(TopOpeBRepDS_Surface(S1, DStr.ChangeSurface(Isurf).Tolerance())));
              // update history
              if (myEVIMap.IsBound(EdgeSpine))
              {
                NCollection_List<int>::Iterator itl(myEVIMap.ChangeFind(EdgeSpine));
                for (; itl.More(); itl.Next())
                {
                  if (itl.Value() == Isurf)
                  {
                    myEVIMap.ChangeFind(EdgeSpine).Remove(itl);
                    break;
                  }
                }
                myEVIMap.ChangeFind(EdgeSpine).Append(Fd->Surf());
              }
              else
              {
                NCollection_List<int> IndexList;
                IndexList.Append(Fd->Surf());
                myEVIMap.Bind(EdgeSpine, IndexList);
              }
              ////////////////
              Isurf = Fd->Surf();
            }
          }
        }
      }
      if (!inters.IsDone() || (inters.NbPoints() == 0))
      {
        occ::handle<Geom_BSplineCurve> cd  = occ::down_cast<Geom_BSplineCurve>(C);
        occ::handle<Geom_BezierCurve>  cd1 = occ::down_cast<Geom_BezierCurve>(C);
        if (!cd.IsNull() || !cd1.IsNull())
        {
          BRep_Builder BRE;
          Sface = BRep_Tool::Surface(Face[nb]);
          ChFi3d_ExtendSurface(Sface, prolface[nb]);
          double tol = BRep_Tool::Tolerance(F);
          BRE.MakeFace(faceprol[nb], Sface, Face[nb].Location(), tol);
          if (nb && !prolface[nb - 1])
          {
            ChFi3d_ExtendSurface(Sfacemoins1, prolface[nb - 1]);
            if (prolface[nb - 1])
            {
              tol = BRep_Tool::Tolerance(F);
              BRE.MakeFace(faceprol[nb - 1], Sfacemoins1, F.Location(), tol);
            }
          }
          else
          {
            int prol = 0;
            ChFi3d_ExtendSurface(Sfacemoins1, prol);
          }
          GeomInt_IntSS InterSS(Sfacemoins1, Sface, 1.e-7, true, true, true);
          if (InterSS.IsDone())
          {
            trouve = false;
            for (int i = 1; i <= InterSS.NbLines() && !trouve; i++)
            {
              extend  = true;
              cint    = InterSS.Line(i);
              C2dint1 = InterSS.LineOnS1(i);
              C2dint2 = InterSS.LineOnS2(i);
              Cad.Load(cint);
              inters.Perform(HC, HGs);
              trouve = inters.IsDone() && inters.NbPoints() != 0;
              // eap occ293, eval tolex on finally trimmed curves
              //               occ::handle<GeomAdaptor_Surface> H1=new
              //               GeomAdaptor_Surface(Sfacemoins1); occ::handle<GeomAdaptor_Surface>
              //               H2=new GeomAdaptor_Surface(Sface);
              //              tolex=ChFi3d_EvalTolReached(H1,C2dint1,H2,C2dint2,cint);
              tolex = InterSS.TolReached3d();
            }
          }
        }
      }
      if (inters.IsDone())
      {
        nbp = inters.NbPoints();
        if (nbp == 0)
        {
          if (nb == 0 || nb == nbface)
          {
            intersOnSameFailed = true;
          }
          else
          {
            PerformMoreThreeCorner(Index, 1);
            return;
          }
        }
        else
        {
          gp_Pnt P       = BRep_Tool::Pnt(Vtx);
          double distmin = P.Distance(inters.Point(1).Pnt());
          nbp            = 1;
          for (int i = 2; i <= inters.NbPoints(); i++)
          {
            dist = P.Distance(inters.Point(i).Pnt());
            if (dist < distmin)
            {
              distmin = dist;
              nbp     = i;
            }
          }
          gp_Pnt2d pt2d(inters.Point(nbp).U(), inters.Point(nbp).V());
          pfil2    = pt2d;
          paredge2 = inters.Point(nbp).W();
          if (!extend)
          {
            cfacemoins1 = BRep_Tool::CurveOnSurface(E2, F, u2, v2);
            if (cfacemoins1.IsNull())
            {
              throw Standard_ConstructionError("Failed to get p-curve of edge");
            }
            cface = BRep_Tool::CurveOnSurface(E2, Face[nb], u2, v2);
            if (cface.IsNull())
            {
              throw Standard_ConstructionError("Failed to get p-curve of edge");
            }
            cfacemoins1->D0(paredge2, pfac2);
            cface->D0(paredge2, pint);
          }
          else if (C2dint1.IsNull() || C2dint2.IsNull())
          {
            throw Standard_ConstructionError("Failed to get p-curve of edge");
          }
          else
          {
            C2dint1->D0(paredge2, pfac2);
            C2dint2->D0(paredge2, pint);
          }
        }
      }
      else
      {
        throw Standard_Failure("IntersectionAtEnd: pb intersection Face cb");
      }
    }
    else
    {
      Hc2 = BRep_Tool::CurveOnSurface(E2, Face[nbface - 1], Ubid, Ubid);
      if (Hc2.IsNull())
      {
        // curve 2d is not found,  Sfacemoins1 is extended CV2.Point() is projected there

        ChFi3d_ExtendSurface(Sfacemoins1, prolface[0]);
        if (prolface[0])
        {
          BRep_Builder BRE;
          extend     = true;
          double tol = BRep_Tool::Tolerance(F);
          BRE.MakeFace(faceprol[nb - 1], Sfacemoins1, F.Location(), tol);
          GeomAdaptor_Surface Asurf;
          Asurf.Load(Sfacemoins1);
          Extrema_ExtPS ext(CV2.Point(), Asurf, tol, tol, Extrema_ExtFlag_MIN);
          double        uc2, vc2;
          if (ext.IsDone())
          {
            ext.Point(1).Parameter(uc2, vc2);
            pfac2.SetX(uc2);
            pfac2.SetY(vc2);
          }
        }
      }
      else
      {
        pfac2 = Hc2->Value(CV2.ParameterOnArc());
      }
      paredge2 = CV2.ParameterOnArc();
      if (Fi2.LineIndex() != 0)
      {
        pfil2 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(isfirst));
      }
      else
      {
        pfil2 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(!isfirst));
      }
    }
    if (!nb)
    {
      continue; // found paredge1 on Edge[0] in OnSame situation on F1
    }

    if (nb == nbface && isOnSame2)
    {
      // update interference param on Fi2 and point of CV2
      if (prolface[nb - 1])
      {
        Bs.Initialize(faceprol[nb - 1]);
      }
      else
      {
        Bs.Initialize(Face[nb - 1]);
      }
      const occ::handle<Geom_Curve>& c3df = DStr.Curve(Fi2.LineIndex()).Curve();
      double                         Ufi  = Fi1.Parameter(isfirst);
      ChFiDS_FaceInterference&       Fi   = Fd->ChangeInterferenceOnS2();
      if (!IntersUpdateOnSame(HGs,
                              HBs,
                              c3df,
                              F2,
                              F,
                              Edge[nb],
                              Vtx,
                              isfirst,
                              10 * tolapp3d, // in
                              Fi,
                              CV2,
                              pfac2,
                              Ufi))
      { // out
        throw Standard_Failure("IntersectionAtEnd: pb intersection Face - Fi");
      }
      Fi2 = Fi;
      if (intersOnSameFailed || isOffTheEnd(E2, CV2))
      { // probable at fillet building
        // look for paredge2
        Geom2dAPI_ProjectPointOnCurve proj;
        if (extend)
        {
          proj.Init(pfac2, C2dint2);
        }
        else
        {
          proj.Init(pfac2, BRep_Tool::CurveOnSurface(E2, Face[nbface - 1], Ubid, Ubid));
        }
        paredge2 = proj.LowerDistanceParameter();
        // and the end on the blend is that of its contact, not the touch found on the edge
        pfil2 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(isfirst));
      }
      // update stripe point
      TopOpeBRepDS_Point tpoint(CV2.Point(), tolapp3d);
      indpoint2 = DStr.AddPoint(tpoint);
      stripe->SetIndexPoint(indpoint2, isfirst, 2);
      // reset arc of CV2
      TopoDS_Vertex vert1, vert2;
      TopExp::Vertices(Edge[nbface], vert1, vert2);
      TopAbs_Orientation arcOri = Vtx.IsSame(vert1) ? TopAbs_FORWARD : TopAbs_REVERSED;
      CV2.SetArc(tolapp3d, Edge[nbface], paredge2, arcOri);
    }

    if (prolface[nb - 1])
    {
      Bs.Initialize(faceprol[nb - 1]);
    }
    else
    {
      Bs.Initialize(Face[nb - 1]);
    }

    // offset of parameters if they are not in the same period

    // commented by eap 30 May 2002 occ354
    // the following code may cause trimming a wrong part of periodic surface

    //     double  deb,xx1,xx2;
    //     bool  moins2pi,moins2pi1,moins2pi2;
    //     if (DStr.Surface(Fd->Surf()).Surface()->IsUPeriodic()) {
    //       deb=pfildeb.X();
    //       xx1=pfil1.X();
    //       xx2=pfil2.X();
    //       moins2pi=std::abs(deb)< std::abs(std::abs(deb)-2*M_PI);
    //       moins2pi1=std::abs(xx1)< std::abs(std::abs(xx1)-2*M_PI);
    //       moins2pi2=std::abs(xx2)< std::abs(std::abs(xx2)-2*M_PI);
    //       if (moins2pi1!=moins2pi2) {
    //         if  (moins2pi) {
    //           if (!moins2pi1) xx1=xx1-2*M_PI;
    //           if (!moins2pi2) xx2=xx2-2*M_PI;
    //         }
    //         else {
    //           if (moins2pi1) xx1=xx1+2*M_PI;
    //           if (moins2pi2) xx2=xx2+2*M_PI;
    //         }
    //       }
    //       pfil1.SetX(xx1);
    //       pfil2.SetX(xx2);
    //     }
    //     if (couture || Sfacemoins1->IsUPeriodic()) {

    //       double ufmin,ufmax,vfmin,vfmax;
    //       BRepTools::UVBounds(Face[nb-1],ufmin,ufmax,vfmin,vfmax);
    //       deb=ufmin;
    //       xx1=pfac1.X();
    //       xx2=pfac2.X();
    //       moins2pi=std::abs(deb)< std::abs(std::abs(deb)-2*M_PI);
    //       moins2pi1=std::abs(xx1)< std::abs(std::abs(xx1)-2*M_PI);
    //       moins2pi2=std::abs(xx2)< std::abs(std::abs(xx2)-2*M_PI);
    //       if (moins2pi1!=moins2pi2) {
    //         if  (moins2pi) {
    //           if (!moins2pi1) xx1=xx1-2*M_PI;
    //           if (!moins2pi2) xx2=xx2-2*M_PI;
    //         }
    //         else {
    //           if (moins2pi1) xx1=xx1+2*M_PI;
    //           if (moins2pi2) xx2=xx2+2*M_PI;
    //         }
    //       }
    //       pfac1.SetX(xx1);
    //       pfac2.SetX(xx2);
    //     }

    Pardeb(1) = pfil1.X();
    Pardeb(2) = pfil1.Y();
    Pardeb(3) = pfac1.X();
    Pardeb(4) = pfac1.Y();
    Parfin(1) = pfil2.X();
    Parfin(2) = pfil2.Y();
    Parfin(3) = pfac2.X();
    Parfin(4) = pfac2.Y();

    double uu1, uu2, vv1, vv2;
    ChFi3d_Boite(pfac1, pfac2, uu1, uu2, vv1, vv2);
    ChFi3d_BoundFac(Bs, uu1, uu2, vv1, vv2);

    //////////////////////////////////////////////////////////////////////
    // calculate intersections face - fillet
    //////////////////////////////////////////////////////////////////////

    if (!ChFi3d_ComputeCurves(HGs,
                              HBs,
                              Pardeb,
                              Parfin,
                              Cc,
                              Ps,
                              Pc,
                              tolapp3d,
                              tol2d,
                              tolreached,
                              nbface == 1))
    {
      PerformMoreThreeCorner(Index, 1);
      return;
    }
    // storage of information in the data structure

    // evaluate tolerances
    p1 = Cc->FirstParameter();
    p2 = Cc->LastParameter();
    double   to1, to2;
    gp_Pnt2d p2d1, p2d2;
    gp_Pnt   P1, P2, P3, P4, P5, P6, P7, P8;
    HGs->D0(Pardeb(1), Pardeb(2), P1);
    HGs->D0(Parfin(1), Parfin(2), P2);
    HBs->D0(Pardeb(3), Pardeb(4), P3);
    HBs->D0(Parfin(3), Parfin(4), P4);
    Pc->D0(p1, p2d1);
    Pc->D0(p2, p2d2);
    HBs->D0(p2d1.X(), p2d1.Y(), P7);
    HBs->D0(p2d2.X(), p2d2.Y(), P8);
    Ps->D0(p1, p2d1);
    Ps->D0(p2, p2d2);
    HGs->D0(p2d1.X(), p2d1.Y(), P5);
    HGs->D0(p2d2.X(), p2d2.Y(), P6);
    to1 = std::max(P1.Distance(P5) + P3.Distance(P7), tolreached);
    to2 = std::max(P2.Distance(P6) + P4.Distance(P8), tolreached);

    //////////////////////////////////////////////////////////////////////
    // storage in the DS of the intersection curve
    //////////////////////////////////////////////////////////////////////

    bool Isvtx1 = false;
    bool Isvtx2 = false;
    int  indice;

    if (nb == 1)
    {
      indpoint1 = stripe->IndexPoint(isfirst, 1);
      if (!CV1.IsVertex())
      {
        TopOpeBRepDS_Point& tpt = DStr.ChangePoint(indpoint1);
        tpt.Tolerance(std::max(tpt.Tolerance(), to1));
      }
      else
      {
        Isvtx1 = true;
      }
    }
    if (nb == nbface)
    {
      indpoint2 = stripe->IndexPoint(isfirst, 2);
      if (!CV2.IsVertex())
      {
        TopOpeBRepDS_Point& tpt = DStr.ChangePoint(indpoint2);
        tpt.Tolerance(std::max(tpt.Tolerance(), to2));
      }
      else
      {
        Isvtx2 = true;
      }
    }
    else
    {
      gp_Pnt             point = Cc->Value(Cc->LastParameter());
      TopOpeBRepDS_Point tpoint(point, to2);
      indpoint2 = DStr.AddPoint(tpoint);
    }

    if (nb != 1)
    {
      TopOpeBRepDS_Point& tpt = DStr.ChangePoint(indpoint1);
      tpt.Tolerance(std::max(tpt.Tolerance(), to1));
    }
    TopOpeBRepDS_Curve tcurv3d(Cc, tolreached);
    indcurve[nb - 1] = DStr.AddCurve(tcurv3d);

    Interfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD,
                                   indcurve[nb - 1],
                                   indpoint1,
                                   Cc->FirstParameter(),
                                   Isvtx1);

    Interfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED,
                                   indcurve[nb - 1],
                                   indpoint2,
                                   Cc->LastParameter(),
                                   Isvtx2);

    DStr.ChangeCurveInterferences(indcurve[nb - 1]).Append(Interfp1);
    DStr.ChangeCurveInterferences(indcurve[nb - 1]).Append(Interfp2);

    //////////////////////////////////////////////////////////////////////
    // storage for the face
    //////////////////////////////////////////////////////////////////////

    TopAbs_Orientation ori = TopAbs_FORWARD;
    orface                 = Face[nb - 1].Orientation();
    if (orface == orsurfdata)
    {
      orien = TopAbs::Reverse(orcourbe);
    }
    else
    {
      orien = orcourbe;
    }
    // limitation of edges of faces
    if (nb == 1)
    {
      int Iarc1 = DStr.AddShape(Edge[0]);
      Interfedge[0] =
        ChFi3d_FilPointInDS(CV1.TransitionOnArc(), Iarc1, indpoint1, paredge1, Isvtx1);
      // DStr.ChangeShapeInterferences(Edge[0]).Append(Interfp1);
    }
    if (nb == nbface)
    {
      int Iarc2 = DStr.AddShape(Edge[nb]);
      Interfedge[nb] =
        ChFi3d_FilPointInDS(CV2.TransitionOnArc(), Iarc2, indpoint2, paredge2, Isvtx2);
      // DStr.ChangeShapeInterferences(Edge[nb]).Append(Interfp2);
    }

    if (nb != nbface || oneintersection1 || oneintersection2)
    {
      if (nface == 3)
      {
        V1 = TopExp::FirstVertex(Edge[nb]);
        V2 = TopExp::LastVertex(Edge[nb]);
        if (containV(F1, V1) || containV(F2, V1))
        {
          ori = TopAbs_FORWARD;
        }
        else if (containV(F1, V2) || containV(F2, V2))
        {
          ori = TopAbs_REVERSED;
        }
        else
        {
          throw Standard_Failure("IntersectionAtEnd : pb orientation");
        }

        if (containV(F1, V1) && containV(F1, V2))
        {
          dist1 = (BRep_Tool::Pnt(V1)).Distance(BRep_Tool::Pnt(Vtx));
          dist2 = (BRep_Tool::Pnt(V2)).Distance(BRep_Tool::Pnt(Vtx));
          if (dist1 < dist2)
          {
            ori = TopAbs_FORWARD;
          }
          else
          {
            ori = TopAbs_REVERSED;
          }
        }
        if (containV(F2, V1) && containV(F2, V2))
        {
          dist1 = (BRep_Tool::Pnt(V1)).Distance(BRep_Tool::Pnt(Vtx));
          dist2 = (BRep_Tool::Pnt(V2)).Distance(BRep_Tool::Pnt(Vtx));
          if (dist1 < dist2)
          {
            ori = TopAbs_FORWARD;
          }
          else
          {
            ori = TopAbs_REVERSED;
          }
        }
      }
      else
      {
        if (TopExp::FirstVertex(Edge[nb]).IsSame(Vtx))
        {
          ori = TopAbs_FORWARD;
        }
        else
        {
          ori = TopAbs_REVERSED;
        }
      }
      if (!extend && !(oneintersection1 || oneintersection2))
      {
        int Iarc2      = DStr.AddShape(Edge[nb]);
        Interfedge[nb] = ChFi3d_FilPointInDS(ori, Iarc2, indpoint2, paredge2);
        //  DStr.ChangeShapeInterferences(Edge[nb]).Append(Interfp2);
      }
      else
      {
        if (!(oneintersection1 || oneintersection2))
        {
          proledge[nb] = true;
        }
        int    indp1, indp2, ind;
        gp_Pnt pext;
        double ubid, vbid;
        pext = BRep_Tool::Pnt(Vtx);
        GeomAdaptor_Curve       cad;
        occ::handle<Geom_Curve> csau;
        if (!(oneintersection1 || oneintersection2))
        {
          cad.Load(cint);
          csau = cint;
        }
        else
        {
          csau                              = BRep_Tool::Curve(edgesau, ubid, vbid);
          occ::handle<Geom_BoundedCurve> C1 = occ::down_cast<Geom_BoundedCurve>(csau);
          if (oneintersection1 && extend)
          {
            if (!C1.IsNull())
            {
              gp_Pnt Pl;
              Pl = C1->Value(C1->LastParameter());
              // bool sens;
              sens = Pl.Distance(pext) < tolpt;
              GeomLib::ExtendCurveToPoint(C1, CV1.Point(), 1, sens != 0);
              csau = C1;
            }
          }
          else if (oneintersection2 && extend)
          {
            if (!C1.IsNull())
            {
              gp_Pnt Pl;
              Pl = C1->Value(C1->LastParameter());
              // bool sens;
              sens = Pl.Distance(pext) < tolpt;
              GeomLib::ExtendCurveToPoint(C1, CV2.Point(), 1, sens != 0);
              csau = C1;
            }
          }
          cad.Load(csau);
        }
        double par1, par2, par, ParVtx;
        bool   vtx1 = false;
        bool   vtx2 = false;
        par1        = ChFi3d_NearestParameter(pext, cad, tolpt);
        ParVtx      = par1;
        if (oneintersection1 || oneintersection2)
        {
          if (oneintersection2)
          {
            pext = CV2.Point();
            ind  = indpoint2;
          }
          else
          {
            pext = CV1.Point();
            ind  = indpoint1;
          }
          par2 = ChFi3d_NearestParameter(pext, cad, tolpt);
        }
        else
        {
          par2 = paredge2;
          ind  = indpoint2;
        }
        if (par1 > par2)
        {
          indp1 = ind;
          indp2 = DStr.AddShape(Vtx);
          vtx2  = true;
          par   = par1;
          par1  = par2;
          par2  = par;
        }
        else
        {
          indp1 = DStr.AddShape(Vtx);
          indp2 = ind;
          vtx1  = true;
        }
        occ::handle<Geom_Curve> Ct = new Geom_TrimmedCurve(csau, par1, par2);
        TopAbs_Orientation      orient;
        Cc->D0(Cc->FirstParameter(), P1);
        Cc->D0(Cc->LastParameter(), P2);
        Ct->D0(Ct->FirstParameter(), P3);
        Ct->D0(Ct->LastParameter(), P4);
        if (P2.Distance(P3) < tolpt || P1.Distance(P4) < tolpt)
        {
          orient = orien;
        }
        else
        {
          orient = TopAbs::Reverse(orien);
        }
        if (oneintersection1 || oneintersection2)
        {
          indice = DStr.AddShape(Face[0]);
          if (extend)
          {
            DStr.SetNewSurface(Face[0], Sfacemoins1);
            ComputeCurve2d(Ct, faceprol[0], C2dint1);
          }
          else
          {
            TopoDS_Edge aLocalEdge = edgesau;
            if (edgesau.Orientation() != orient)
            {
              aLocalEdge.Reverse();
            }
            C2dint1 = BRep_Tool::CurveOnSurface(aLocalEdge, Face[0], ubid, vbid);
          }
        }
        else
        {
          indice = DStr.AddShape(Face[nb - 1]);
          DStr.SetNewSurface(Face[nb - 1], Sfacemoins1);
        }
        //// for periodic 3d curves ////
        if (cad.IsPeriodic() && !C2dint1.IsNull())
        {
          gp_Pnt2d                      P2d = BRep_Tool::Parameters(Vtx, Face[0]);
          Geom2dAPI_ProjectPointOnCurve Projector(P2d, C2dint1);
          par          = Projector.LowerDistanceParameter();
          double shift = par - ParVtx;
          if (std::abs(shift) > Precision::Confusion())
          {
            par1 += shift;
            par2 += shift;
          }
        }
        ////////////////////////////////

        Ct = new Geom_TrimmedCurve(csau, par1, par2);
        if (oneintersection1 || oneintersection2)
        {
          tolex = 10 * BRep_Tool::Tolerance(edgesau);
        }
        if (extend)
        {
          // the curve on the face prolonged is null where the projection finds none: the end is not
          // built, and the vertex is named as the one where the blend stopped
          if (C2dint1.IsNull() || (!Sface.IsNull() && C2dint2.IsNull()))
          {
            throw Standard_Failure("the end of a blend has no curve on the face it prolongs");
          }
          occ::handle<GeomAdaptor_Surface> H1, H2;
          H1 = new GeomAdaptor_Surface(Sfacemoins1);
          if (Sface.IsNull())
          {
            tolex = std::max(tolex, ChFi3d_EvalTolReached(H1, C2dint1, H1, C2dint1, Ct));
          }
          else
          {
            H2    = new GeomAdaptor_Surface(Sface);
            tolex = std::max(tolex, ChFi3d_EvalTolReached(H1, C2dint1, H2, C2dint2, Ct));
          }
        }
        TopOpeBRepDS_Curve tcurv(Ct, tolex);
        int                indcurv;
        indcurv  = DStr.AddCurve(tcurv);
        Interfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD, indcurv, indp1, par1, vtx1);
        Interfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED, indcurv, indp2, par2, vtx2);
        DStr.ChangeCurveInterferences(indcurv).Append(Interfp1);
        DStr.ChangeCurveInterferences(indcurv).Append(Interfp2);

        // no curve is laid on a face as null: the build of the faces reads every one it is given
        if (C2dint1.IsNull())
        {
          throw Standard_Failure("the end of a blend has no curve on the face it ends on");
        }
        Interfc = ChFi3d_FilCurveInDS(indcurv, indice, C2dint1, orient);
        DStr.ChangeShapeInterferences(indice).Append(Interfc);
        if (oneintersection1 || oneintersection2)
        {
          indice = DStr.AddShape(facesau);
          if (facesau.Orientation() == Face[0].Orientation())
          {
            orient = TopAbs::Reverse(orient);
          }
          if (extend)
          {
            ComputeCurve2d(Ct, faceprol[1], C2dint2);
          }
          else
          {
            TopoDS_Edge aLocalEdge = edgesau;
            if (edgesau.Orientation() != orient)
            {
              aLocalEdge.Reverse();
            }
            C2dint2 = BRep_Tool::CurveOnSurface(aLocalEdge, facesau, ubid, vbid);
            // Reverse for case of edgesau on closed surface (Face[0] is equal to facesau)
          }
        }
        else
        {
          indice = DStr.AddShape(Face[nb]);
          DStr.SetNewSurface(Face[nb], Sface);
          if (Face[nb].Orientation() == Face[nb - 1].Orientation())
          {
            orient = TopAbs::Reverse(orient);
          }
        }
        if (!bordlibre)
        {
          if (C2dint2.IsNull())
          {
            throw Standard_Failure("the end of a blend has no curve on the face beyond it");
          }
          Interfc = ChFi3d_FilCurveInDS(indcurv, indice, C2dint2, orient);
          DStr.ChangeShapeInterferences(indice).Append(Interfc);
        }
      }
    }

    if (checkShrink
        && IsShrink(Ps, p1, p2, checkShrParam, isUShrink, Precision::Parametric(tolreached)))
    {
      shrink[nb - 1] = 1;
      // store section face-chamf curve for previous SurfData
      // Suppose Fd and SDprev are parametrized similarly
      if (!isShrink)
      { // first time
        const ChFiDS_FaceInterference& Fi = SDprev->InterferenceOnS1();
        gp_Pnt2d                       UV = Fi.PCurveOnSurf()->Value(Fi.Parameter(isfirst));
        prevSDParam                       = isUShrink ? UV.X() : UV.Y();
      }
      gp_Pnt2d UV1 = p2d1, UV2 = p2d2;
      UV1.SetCoord(isUShrink ? 1 : 2, prevSDParam);
      UV2.SetCoord(isUShrink ? 1 : 2, prevSDParam);
      double aTolreached;
      ChFi3d_ComputePCurv(Cc,
                          UV1,
                          UV2,
                          Ps,
                          DStr.Surface(SDprev->Surf()).Surface(),
                          p1,
                          p2,
                          tolapp3d,
                          aTolreached);
      TopOpeBRepDS_Curve& TCurv = DStr.ChangeCurve(indcurve[nb - 1]);
      TCurv.Tolerance(std::max(TCurv.Tolerance(), aTolreached));

      InterfPS[nb - 1] = ChFi3d_FilCurveInDS(indcurve[nb - 1], IsurfPrev, Ps, orcourbe);
      DStr.ChangeSurfaceInterferences(IsurfPrev).Append(InterfPS[nb - 1]);

      if (isOnSame2)
      {
        midP2d    = p2d2;
        midIpoint = indpoint2;
      }
      else if (!isShrink)
      {
        midP2d    = p2d1;
        midIpoint = indpoint1;
      }
      isShrink = true;
    } // end if shrink

    indice           = DStr.AddShape(Face[nb - 1]);
    InterfPC[nb - 1] = ChFi3d_FilCurveInDS(indcurve[nb - 1], indice, Pc, orien);
    if (!shrink[nb - 1])
    {
      InterfPS[nb - 1] = ChFi3d_FilCurveInDS(indcurve[nb - 1], Isurf, Ps, orcourbe);
    }
    indpoint1 = indpoint2;

  } // end loop on faces being intersected with ChFi

  if (isOnSame1)
  {
    CV1.Reset();
  }
  if (isOnSame2)
  {
    CV2.Reset();
  }

  for (nb = 1; nb <= nbface; nb++)
  {
    int indice = DStr.AddShape(Face[nb - 1]);
    DStr.ChangeShapeInterferences(indice).Append(InterfPC[nb - 1]);
    if (!shrink[nb - 1])
    {
      DStr.ChangeSurfaceInterferences(Isurf).Append(InterfPS[nb - 1]);
    }
    if (!proledge[nb - 1])
    {
      DStr.ChangeShapeInterferences(Edge[nb - 1]).Append(Interfedge[nb - 1]);
    }
  }
  DStr.ChangeShapeInterferences(Edge[nbface]).Append(Interfedge[nbface]);

  if (!isShrink)
  {
    stripe->InDS(isfirst);
  }
  else
  {
    // compute curves for !<isfirst> end of <Fd> and <isfirst> end of previous <SurfData>

    // for Fd
    // Bnd_Box box;
    gp_Pnt2d UV, UV1 = midP2d, UV2 = midP2d;
    if (isOnSame1)
    {
      UV = UV2 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(!isfirst));
    }
    else
    {
      UV = UV1 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(!isfirst));
    }
    double                    aTolreached;
    occ::handle<Geom_Curve>   C3d;
    occ::handle<Geom_Surface> aSurf = DStr.Surface(Fd->Surf()).Surface();
    // box.Add(aSurf->Value(UV.X(), UV.Y()));

    ChFi3d_ComputeArete(CV1,
                        UV1,
                        CV2,
                        UV2,
                        aSurf, // in
                        C3d,
                        Ps,
                        p1,
                        p2,
                        tolapp3d,
                        tol2d,
                        aTolreached,
                        0); // out except tolers

    indpoint1 = indpoint2 = midIpoint;
    gp_Pnt point;
    if (isOnSame1)
    {
      point = C3d->Value(p2);
      TopOpeBRepDS_Point tpoint(point, aTolreached);
      indpoint2 = DStr.AddPoint(tpoint);
      UV        = Ps->Value(p2);
    }
    else
    {
      point = C3d->Value(p1);
      TopOpeBRepDS_Point tpoint(point, aTolreached);
      indpoint1 = DStr.AddPoint(tpoint);
      UV        = Ps->Value(p1);
    }
    // box.Add(point);
    // box.Add(aSurf->Value(UV.X(), UV.Y()));

    TopOpeBRepDS_Curve Crv   = TopOpeBRepDS_Curve(C3d, aTolreached);
    int                Icurv = DStr.AddCurve(Crv);
    Interfp1                 = ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv, indpoint1, p1, false);
    Interfp2                 = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv, indpoint2, p2, false);
    Interfc                  = ChFi3d_FilCurveInDS(Icurv, Isurf, Ps, orcourbe);
    DStr.ChangeCurveInterferences(Icurv).Append(Interfp1);
    DStr.ChangeCurveInterferences(Icurv).Append(Interfp2);
    DStr.ChangeSurfaceInterferences(Isurf).Append(Interfc);

    // for SDprev
    aSurf = DStr.Surface(SDprev->Surf()).Surface();
    UV1.SetCoord(isUShrink ? 1 : 2, prevSDParam);
    UV2.SetCoord(isUShrink ? 1 : 2, prevSDParam);

    ChFi3d_ComputePCurv(C3d, UV1, UV2, Pc, aSurf, p1, p2, tolapp3d, aTolreached);

    Crv.Tolerance(std::max(Crv.Tolerance(), aTolreached));
    Interfc = ChFi3d_FilCurveInDS(Icurv, IsurfPrev, Pc, TopAbs::Reverse(orcourbe));
    DStr.ChangeSurfaceInterferences(IsurfPrev).Append(Interfc);

    // UV = isOnSame1 ? UV2 : UV1;
    // box.Add(aSurf->Value(UV.X(), UV.Y()));
    // UV = Ps->Value(isOnSame1 ? p2 : p1);
    // box.Add(aSurf->Value(UV.X(), UV.Y()));
    // ChFi3d_SetPointTolerance(DStr,box, isOnSame1 ? indpoint2 : indpoint1);

    // to process properly this case in ChFi3d_FilDS()
    stripe->InDS(isfirst, 2);
    Fd->ChangeInterference(isOnSame1 ? 2 : 1).SetLineIndex(0);
    ChFiDS_CommonPoint& CPprev1 = SDprev->ChangeVertex(isfirst, isOnSame1 ? 2 : 1);
    ChFiDS_CommonPoint& CPlast1 = Fd->ChangeVertex(isfirst, isOnSame1 ? 2 : 1);
    ChFiDS_CommonPoint& CPlast2 = Fd->ChangeVertex(!isfirst, isOnSame1 ? 2 : 1);
    if (CPprev1.IsOnArc())
    {
      CPlast1 = CPprev1;
      CPprev1.Reset();
      CPprev1.SetPoint(CPlast1.Point());
      CPlast2.Reset();
      CPlast2.SetPoint(CPlast1.Point());
    }

    // in shrink case, self intersection is possible at <midIpoint>,
    // eval its tolerance intersecting Ps and Pcurve at end.
    // Find end curves closest to shrinked part
    for (nb = 0; nb < nbface; nb++)
    {
      if (isOnSame1 ? shrink[nb + 1] : !shrink[nb])
      {
        break;
      }
    }
    occ::handle<Geom_Curve>   Cend  = DStr.Curve(indcurve[nb]).Curve();
    occ::handle<Geom2d_Curve> PCend = InterfPS[nb]->PCurve();
    // point near which self intersection may occur
    TopOpeBRepDS_Point& Pds   = DStr.ChangePoint(midIpoint);
    const gp_Pnt&       Pvert = Pds.Point();
    double              tol   = Pds.Tolerance();

    Geom2dAdaptor_Curve PC1(Ps), PC2(PCend);
    Geom2dInt_GInter    Intersector(PC1, PC2, Precision::PConfusion(), Precision::PConfusion());
    if (!Intersector.IsDone())
    {
      return;
    }
    for (nb = 1; nb <= Intersector.NbPoints(); nb++)
    {
      const IntRes2d_IntersectionPoint& ip   = Intersector.Point(nb);
      gp_Pnt                            Pint = C3d->Value(ip.ParamOnFirst());
      tol                                    = std::max(tol, Pvert.Distance(Pint));
      Pint                                   = Cend->Value(ip.ParamOnSecond());
      tol                                    = std::max(tol, Pvert.Distance(Pint));
    }
    for (nb = 1; nb <= Intersector.NbSegments(); nb++)
    {
      const IntRes2d_IntersectionSegment& is = Intersector.Segment(nb);
      if (is.HasFirstPoint())
      {
        const IntRes2d_IntersectionPoint& ip   = is.FirstPoint();
        gp_Pnt                            Pint = C3d->Value(ip.ParamOnFirst());
        tol                                    = std::max(tol, Pvert.Distance(Pint));
        Pint                                   = Cend->Value(ip.ParamOnSecond());
        tol                                    = std::max(tol, Pvert.Distance(Pint));
      }
      if (is.HasLastPoint())
      {
        const IntRes2d_IntersectionPoint& ip   = is.LastPoint();
        gp_Pnt                            Pint = C3d->Value(ip.ParamOnFirst());
        tol                                    = std::max(tol, Pvert.Distance(Pint));
        Pint                                   = Cend->Value(ip.ParamOnSecond());
        tol                                    = std::max(tol, Pvert.Distance(Pint));
      }
    }
    Pds.Tolerance(tol);
  }
}

//  Modified by Sergey KHROMOV - Thu Apr 11 12:23:40 2002 Begin

//=======================================================================
// function : PerformMoreSurfdata
// purpose  :  determine intersections at end on several surfdata
//=======================================================================
void ChFi3d_Builder::PerformMoreSurfdata(const int Index)
{
  TopOpeBRepDS_DataStructure&                         DStr       = myDS->ChangeDS();
  const NCollection_List<occ::handle<ChFiDS_Stripe>>& aLOfStripe = myVDataMap(Index);
  occ::handle<ChFiDS_Stripe>                          aStripe;
  occ::handle<ChFiDS_Spine>                           aSpine;
  double                                              aTol3d = 1.e-4;

  if (aLOfStripe.IsEmpty())
  {
    return;
  }

  aStripe = aLOfStripe.First();
  aSpine  = aStripe->Spine();

  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& aSeqSurfData =
    aStripe->ChangeSetOfSurfData()->ChangeSequence();
  const TopoDS_Vertex&         aVtx    = myVDataMap.FindKey(Index);
  int                          aSens   = 0;
  int                          anInd   = ChFi3d_IndexOfSurfData(aVtx, aStripe, aSens);
  bool                         isFirst = (aSens == 1);
  int                          anIndPrev;
  occ::handle<ChFiDS_SurfData> aSurfData;
  ChFiDS_CommonPoint           aCP1;
  ChFiDS_CommonPoint           aCP2;
  // the surplus at the end is removed, as MoreSurfdata passed over it
  if (isFirst)
  {
    while (anInd < aSeqSurfData.Length()
           && (aSeqSurfData.Value(anInd)->IndexOfS1() == 0
               || aSeqSurfData.Value(anInd)->IndexOfS2() == 0))
    {
      aSeqSurfData.Remove(anInd);
    }
  }
  else
  {
    while (anInd > 1
           && (aSeqSurfData.Value(anInd)->IndexOfS1() == 0
               || aSeqSurfData.Value(anInd)->IndexOfS2() == 0))
    {
      aSeqSurfData.Remove(anInd);
      anInd--;
    }
  }

  aSurfData = aSeqSurfData.Value(anInd);

  aCP1 = aSurfData->Vertex(isFirst, 1);
  aCP2 = aSurfData->Vertex(isFirst, 2);

  occ::handle<Geom_Surface> aSurfPrev;
  occ::handle<Geom_Surface> aSurf;
  TopoDS_Face               aFace;
  TopoDS_Face               aNeighborFace;

  FindFace(aVtx, aCP1, aCP2, aFace);
  aSurfPrev = BRep_Tool::Surface(aFace);

  if (aSens == 1)
  {
    anIndPrev = anInd + 1;
  }
  else
  {
    anIndPrev = anInd - 1;
  }

  TopoDS_Edge                              anArc1;
  TopoDS_Edge                              anArc2;
  NCollection_List<TopoDS_Shape>::Iterator anIter(myVEMap(aVtx));
  bool                                     isFound = false;

  for (; anIter.More() && !isFound; anIter.Next())
  {
    anArc1 = TopoDS::Edge(anIter.Value());

    if (containE(aFace, anArc1))
    {
      isFound = true;
    }
  }

  isFound = false;
  anIter.Initialize(myVEMap(aVtx));

  for (; anIter.More() && !isFound; anIter.Next())
  {
    anArc2 = TopoDS::Edge(anIter.Value());

    if (containE(aFace, anArc2) && !anArc2.IsSame(anArc1))
    {
      isFound = true;
    }
  }

  // determination of common points aCP1onArc, aCP2onArc and aCP2NotonArc
  // aCP1onArc    is the point on arc of index anInd
  // aCP2onArc    is the point on arc of index anIndPrev
  // aCP2NotonArc is the point of index anIndPrev which is not on arc.

  bool               is1stCP1OnArc;
  bool               is2ndCP1OnArc;
  ChFiDS_CommonPoint aCP1onArc;
  ChFiDS_CommonPoint aCP2onArc;
  ChFiDS_CommonPoint aCP2NotonArc;

  aSurfData = aSeqSurfData.Value(anIndPrev);
  aCP1      = aSurfData->Vertex(isFirst, 1);
  aCP2      = aSurfData->Vertex(isFirst, 2);

  if (aCP1.IsOnArc() && (aCP1.Arc().IsSame(anArc1) || aCP1.Arc().IsSame(anArc2)))
  {
    aCP2onArc     = aCP1;
    aCP2NotonArc  = aCP2;
    is2ndCP1OnArc = true;
  }
  else if (aCP2.IsOnArc() && (aCP2.Arc().IsSame(anArc1) || aCP2.Arc().IsSame(anArc2)))
  {
    aCP2onArc     = aCP2;
    aCP2NotonArc  = aCP1;
    is2ndCP1OnArc = false;
  }
  else
  {
    return;
  }

  aSurfData = aSeqSurfData.Value(anInd);
  aCP1      = aSurfData->Vertex(isFirst, 1);
  aCP2      = aSurfData->Vertex(isFirst, 2);

  if (aCP1.Point().Distance(aCP2onArc.Point()) <= aTol3d)
  {
    aCP1onArc     = aCP2;
    is1stCP1OnArc = false;
  }
  else
  {
    aCP1onArc     = aCP1;
    is1stCP1OnArc = true;
  }

  if (!aCP1onArc.IsOnArc())
  {
    return;
  }

  // determination of neighbor surface
  int indSurface;
  if (is1stCP1OnArc)
  {
    indSurface = myListStripe.First()->SetOfSurfData()->Value(anInd)->IndexOfS1();
  }
  else
  {
    indSurface = myListStripe.First()->SetOfSurfData()->Value(anInd)->IndexOfS2();
  }

  aNeighborFace = TopoDS::Face(myDS->Shape(indSurface));

  // calculation of intersections
  occ::handle<Geom_Curve>   aCracc;
  occ::handle<Geom2d_Curve> aPCurv1;
  double                    aParf;
  double                    aParl;
  double                    aTolReached;

  aSurfData = aSeqSurfData.Value(anInd);

  if (isFirst)
  {
    ChFi3d_ComputeArete(aSurfData->VertexLastOnS1(),
                        aSurfData->InterferenceOnS1().PCurveOnSurf()->Value(
                          aSurfData->InterferenceOnS1().LastParameter()),
                        aSurfData->VertexLastOnS2(),
                        aSurfData->InterferenceOnS2().PCurveOnSurf()->Value(
                          aSurfData->InterferenceOnS2().LastParameter()),
                        DStr.Surface(aSurfData->Surf()).Surface(),
                        aCracc,
                        aPCurv1,
                        aParf,
                        aParl,
                        aTol3d,
                        tol2d,
                        aTolReached,
                        0);
  }
  else
  {
    ChFi3d_ComputeArete(aSurfData->VertexFirstOnS1(),
                        aSurfData->InterferenceOnS1().PCurveOnSurf()->Value(
                          aSurfData->InterferenceOnS1().FirstParameter()),
                        aSurfData->VertexFirstOnS2(),
                        aSurfData->InterferenceOnS2().PCurveOnSurf()->Value(
                          aSurfData->InterferenceOnS2().FirstParameter()),
                        DStr.Surface(aSurfData->Surf()).Surface(),
                        aCracc,
                        aPCurv1,
                        aParf,
                        aParl,
                        aTol3d,
                        tol2d,
                        aTolReached,
                        0);
  }

  // calculation of the index of the line on anInd.
  // aPClineOnSurf is the pcurve on anInd.
  // aPClineOnFace is the pcurve on face.
  ChFiDS_FaceInterference aFI;

  if (is1stCP1OnArc)
  {
    aFI = aSurfData->InterferenceOnS1();
  }
  else
  {
    aFI = aSurfData->InterferenceOnS2();
  }

  occ::handle<Geom_Curve>   aCline;
  occ::handle<Geom2d_Curve> aPClineOnSurf;
  occ::handle<Geom2d_Curve> aPClineOnFace;
  int                       indLine;

  indLine       = aFI.LineIndex();
  aCline        = DStr.Curve(aFI.LineIndex()).Curve();
  aPClineOnSurf = aFI.PCurveOnSurf();
  aPClineOnFace = aFI.PCurveOnFace();

  // intersection between the SurfData number anInd and the Face aFace.
  // Obtaining of curves aCint1, aPCint11 and aPCint12.
  aSurf = DStr.Surface(aSurfData->Surf()).Surface();

  GeomInt_IntSS                    anInterSS(aSurfPrev, aSurf, 1.e-7, true, true, true);
  occ::handle<Geom_Curve>          aCint1;
  occ::handle<Geom2d_Curve>        aPCint11;
  occ::handle<Geom2d_Curve>        aPCint12;
  occ::handle<GeomAdaptor_Surface> H1      = new GeomAdaptor_Surface(aSurfPrev);
  occ::handle<GeomAdaptor_Surface> H2      = new GeomAdaptor_Surface(aSurf);
  double                           aTolex1 = 0.;
  int                              i;
  gp_Pnt                           aPext1;
  gp_Pnt                           aPext2;
  gp_Pnt                           aPext;
  bool                             isPextFound;

  if (!anInterSS.IsDone())
  {
    return;
  }

  isFound = false;

  for (i = 1; i <= anInterSS.NbLines() && !isFound; i++)
  {
    aCint1   = anInterSS.Line(i);
    aPCint11 = anInterSS.LineOnS1(i);
    aPCint12 = anInterSS.LineOnS2(i);
    aTolex1  = ChFi3d_EvalTolReached(H1, aPCint11, H2, aPCint12, aCint1);

    aCint1->D0(aCint1->FirstParameter(), aPext1);
    aCint1->D0(aCint1->LastParameter(), aPext2);

    //  Modified by skv - Mon Jun  7 18:38:57 2004 OCC5898 Begin
    //     if (aPext1.Distance(aCP1onArc.Point()) <= aTol3d ||
    // 	aPext2.Distance(aCP1onArc.Point()))
    if (aPext1.Distance(aCP1onArc.Point()) <= aTol3d
        || aPext2.Distance(aCP1onArc.Point()) <= aTol3d)
    {
      //  Modified by skv - Mon Jun  7 18:38:58 2004 OCC5898 End
      isFound = true;
    }
  }

  if (!isFound)
  {
    return;
  }

  if (aPext1.Distance(aCP2onArc.Point()) > aTol3d && aPext1.Distance(aCP1onArc.Point()) > aTol3d)
  {
    aPext       = aPext1;
    isPextFound = true;
  }
  else if (aPext2.Distance(aCP2onArc.Point()) > aTol3d
           && aPext2.Distance(aCP1onArc.Point()) > aTol3d)
  {
    aPext       = aPext2;
    isPextFound = true;
  }
  else
  {
    isPextFound = false;
  }

  bool   isDoSecondSection = false;
  double aPar              = 0.;

  if (isPextFound)
  {
    GeomAdaptor_Curve aCad(aCracc);
    Extrema_ExtPC     anExt(aPext, aCad, aTol3d);

    if (!anExt.IsDone())
    {
      return;
    }

    isFound = false;
    for (i = 1; i <= anExt.NbExt() && !isFound; i++)
    {
      if (anExt.IsMin(i))
      {
        gp_Pnt aProjPnt = anExt.Point(i).Value();

        if (aPext.Distance(aProjPnt) <= aTol3d)
        {
          aPar              = anExt.Point(i).Parameter();
          isDoSecondSection = true;
        }
      }
    }
  }

  occ::handle<Geom_Curve> aTrCracc;
  TopAbs_Orientation      anOrSD1;
  TopAbs_Orientation      anOrSD2;
  int                     indShape;

  anOrSD1   = aSurfData->Orientation();
  aSurfData = aSeqSurfData.Value(anIndPrev);
  anOrSD2   = aSurfData->Orientation();
  aSurf     = DStr.Surface(aSurfData->Surf()).Surface();

  // The following variables will be used if isDoSecondSection is true
  occ::handle<Geom_Curve>   aCint2;
  occ::handle<Geom2d_Curve> aPCint21;
  occ::handle<Geom2d_Curve> aPCint22;
  double                    aTolex2 = 0.;

  if (isDoSecondSection)
  {
    double aPar1;

    aCracc->D0(aCracc->FirstParameter(), aPext1);

    if (aPext1.Distance(aCP2NotonArc.Point()) <= aTol3d)
    {
      aPar1 = aCracc->FirstParameter();
    }
    else
    {
      aPar1 = aCracc->LastParameter();
    }

    if (aPar1 < aPar)
    {
      aTrCracc = new Geom_TrimmedCurve(aCracc, aPar1, aPar);
    }
    else
    {
      aTrCracc = new Geom_TrimmedCurve(aCracc, aPar, aPar1);
    }

    // Second section
    GeomInt_IntSS anInterSS2(aSurfPrev, aSurf, 1.e-7, true, true, true);

    if (!anInterSS2.IsDone())
    {
      return;
    }

    H1 = new GeomAdaptor_Surface(aSurfPrev);
    H2 = new GeomAdaptor_Surface(aSurf);

    isFound = false;

    for (i = 1; i <= anInterSS2.NbLines() && !isFound; i++)
    {
      aCint2   = anInterSS2.Line(i);
      aPCint21 = anInterSS2.LineOnS1(i);
      aPCint22 = anInterSS2.LineOnS2(i);
      aTolex2  = ChFi3d_EvalTolReached(H1, aPCint21, H2, aPCint22, aCint2);

      aCint2->D0(aCint2->FirstParameter(), aPext1);
      aCint2->D0(aCint2->LastParameter(), aPext2);

      if (aPext1.Distance(aCP2onArc.Point()) <= aTol3d
          || aPext2.Distance(aCP2onArc.Point()) <= aTol3d)
      {
        isFound = true;
      }
    }

    if (!isFound)
    {
      return;
    }
  }
  else
  {
    aTrCracc = new Geom_TrimmedCurve(aCracc, aCracc->FirstParameter(), aCracc->LastParameter());
  }

  // Storage of the data structure

  // calculation of the orientation of line of surfdata number
  // anIndPrev which contains aCP2onArc

  occ::handle<Geom2d_Curve> aPCraccS = GeomProjLib::Curve2d(aTrCracc, aSurf);

  if (is2ndCP1OnArc)
  {
    aFI      = aSurfData->InterferenceOnS1();
    indShape = aSurfData->IndexOfS1();
  }
  else
  {
    aFI      = aSurfData->InterferenceOnS2();
    indShape = aSurfData->IndexOfS2();
  }

  if (indShape <= 0)
  {
    return;
  }

  TopAbs_Orientation aCurOrient;

  aCurOrient = DStr.Shape(indShape).Orientation();
  aCurOrient = TopAbs::Compose(aCurOrient, aSurfData->Orientation());
  aCurOrient = TopAbs::Compose(TopAbs::Reverse(aFI.Transition()), aCurOrient);

  // Filling the data structure
  aSurfData = aSeqSurfData.Value(anInd);

  TopOpeBRepDS_Point aPtCP1(aCP1onArc.Point(), aCP1onArc.Tolerance());
  int                indCP1onArc = DStr.AddPoint(aPtCP1);
  int                indSurf1    = aSurfData->Surf();
  int                indArc1     = DStr.AddShape(aCP1onArc.Arc());
  int                indSol      = aStripe->SolidIndex();

  occ::handle<TopOpeBRepDS_CurvePointInterference> anInterfp1;
  occ::handle<TopOpeBRepDS_CurvePointInterference> anInterfp2;

  anInterfp1 = ChFi3d_FilPointInDS(aCP1onArc.TransitionOnArc(),
                                   indArc1,
                                   indCP1onArc,
                                   aCP1onArc.ParameterOnArc());
  DStr.ChangeShapeInterferences(aCP1onArc.Arc()).Append(anInterfp1);

  NCollection_List<occ::handle<TopOpeBRepDS_Interference>>& SolidInterfs =
    DStr.ChangeShapeInterferences(indSol);
  occ::handle<TopOpeBRepDS_SolidSurfaceInterference> SSI =
    new TopOpeBRepDS_SolidSurfaceInterference(TopOpeBRepDS_Transition(anOrSD1),
                                              TopOpeBRepDS_SOLID,
                                              indSol,
                                              TopOpeBRepDS_SURFACE,
                                              indSurf1);
  SolidInterfs.Append(SSI);

  // deletion of Surface Data.
  aSeqSurfData.Remove(anInd);

  if (!isFirst)
  {
    anInd--;
  }

  aSurfData = aSeqSurfData.Value(anInd);

  // definition of indices of common points in Data Structure

  int indCP2onArc;
  int indCP2NotonArc;

  if (is2ndCP1OnArc)
  {
    aStripe->SetIndexPoint(ChFi3d_IndexPointInDS(aCP2onArc, DStr), isFirst, 1);
    aStripe->SetIndexPoint(ChFi3d_IndexPointInDS(aCP2NotonArc, DStr), isFirst, 2);

    if (isFirst)
    {
      indCP2onArc    = aStripe->IndexFirstPointOnS1();
      indCP2NotonArc = aStripe->IndexFirstPointOnS2();
    }
    else
    {
      indCP2onArc    = aStripe->IndexLastPointOnS1();
      indCP2NotonArc = aStripe->IndexLastPointOnS2();
    }
  }
  else
  {
    aStripe->SetIndexPoint(ChFi3d_IndexPointInDS(aCP2onArc, DStr), isFirst, 2);
    aStripe->SetIndexPoint(ChFi3d_IndexPointInDS(aCP2NotonArc, DStr), isFirst, 1);

    if (isFirst)
    {
      indCP2onArc    = aStripe->IndexFirstPointOnS2();
      indCP2NotonArc = aStripe->IndexFirstPointOnS1();
    }
    else
    {
      indCP2onArc    = aStripe->IndexLastPointOnS2();
      indCP2NotonArc = aStripe->IndexLastPointOnS1();
    }
  }

  int    indPoint1;
  int    indPoint2;
  gp_Pnt aPoint1;
  gp_Pnt aPoint2;

  if (is2ndCP1OnArc)
  {
    aFI      = aSurfData->InterferenceOnS1();
    indShape = aSurfData->IndexOfS1();
  }
  else
  {
    aFI      = aSurfData->InterferenceOnS2();
    indShape = aSurfData->IndexOfS2();
  }

  gp_Pnt2d                                           aP2d;
  occ::handle<TopOpeBRepDS_SurfaceCurveInterference> anInterfc;
  TopAbs_Orientation                                 anOrSurf = aCurOrient;
  TopAbs_Orientation                                 anOrFace = aFace.Orientation();
  int                                                indaFace = DStr.AddShape(aFace);
  int                                                indPoint = indCP2onArc;
  int                                                indCurve;

  aFI.PCurveOnFace()->D0(aFI.LastParameter(), aP2d);
  occ::handle<Geom_Surface> Stemp2 = BRep_Tool::Surface(TopoDS::Face(DStr.Shape(indShape)));
  Stemp2->D0(aP2d.X(), aP2d.Y(), aPoint2);
  aFI.PCurveOnFace()->D0(aFI.FirstParameter(), aP2d);
  Stemp2->D0(aP2d.X(), aP2d.Y(), aPoint1);

  if (isDoSecondSection)
  {
    TopOpeBRepDS_Point tpoint(aPext, aTolex2);
    TopOpeBRepDS_Curve tcint2(aCint2, aTolex2);

    indPoint = DStr.AddPoint(tpoint);
    indCurve = DStr.AddCurve(tcint2);

    aCint2->D0(aCint2->FirstParameter(), aPext1);
    aCint2->D0(aCint2->LastParameter(), aPext2);

    if (aPext1.Distance(aPext) <= aTol3d)
    {
      indPoint1 = indPoint;
      indPoint2 = indCP2onArc;
    }
    else
    {
      indPoint1 = indCP2onArc;
      indPoint2 = indPoint;
    }

    // define the orientation of aCint2
    if (aPext1.Distance(aPoint2) > aTol3d && aPext2.Distance(aPoint1) > aTol3d)
    {
      anOrSurf = TopAbs::Reverse(anOrSurf);
    }

    // ---------------------------------------------------------------
    // storage of aCint2
    anInterfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD, indCurve, indPoint1, aCint2->FirstParameter());
    anInterfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED, indCurve, indPoint2, aCint2->LastParameter());
    DStr.ChangeCurveInterferences(indCurve).Append(anInterfp1);
    DStr.ChangeCurveInterferences(indCurve).Append(anInterfp2);

    // interference of aCint2 on the SurfData number anIndPrev
    anInterfc = ChFi3d_FilCurveInDS(indCurve, aSurfData->Surf(), aPCint22, anOrSurf);

    DStr.ChangeSurfaceInterferences(aSurfData->Surf()).Append(anInterfc);
    // interference of aCint2 on aFace

    if (anOrFace == anOrSD2)
    {
      anOrFace = TopAbs::Reverse(anOrSurf);
    }
    else
    {
      anOrFace = anOrSurf;
    }

    anInterfc = ChFi3d_FilCurveInDS(indCurve, indaFace, aPCint21, anOrFace);
    DStr.ChangeShapeInterferences(indaFace).Append(anInterfc);
  }

  aTrCracc->D0(aTrCracc->FirstParameter(), aPext1);
  aTrCracc->D0(aTrCracc->LastParameter(), aPext2);
  if (aPext1.Distance(aCP2NotonArc.Point()) <= aTol3d)
  {
    indPoint1 = indCP2NotonArc;
    indPoint2 = indPoint;
  }
  else
  {
    indPoint1 = indPoint;
    indPoint2 = indCP2NotonArc;
  }

  // Define the orientation of aTrCracc
  bool   isToReverse;
  gp_Pnt aP1;
  gp_Pnt aP2;
  gp_Pnt aP3;
  gp_Pnt aP4;

  if (isDoSecondSection)
  {
    aTrCracc->D0(aTrCracc->FirstParameter(), aP1);
    aTrCracc->D0(aTrCracc->LastParameter(), aP2);
    aCint2->D0(aCint2->FirstParameter(), aP3);
    aCint2->D0(aCint2->LastParameter(), aP4);
    isToReverse = (aP1.Distance(aP4) > aTol3d && aP2.Distance(aP3) > aTol3d);
  }
  else
  {
    isToReverse = (aPext1.Distance(aPoint2) > aTol3d && aPext2.Distance(aPoint1) > aTol3d);
  }

  if (isToReverse)
  {
    anOrSurf = TopAbs::Reverse(anOrSurf);
  }

  // ---------------------------------------------------------------
  // storage of aTrCracc
  TopOpeBRepDS_Curve tct2(aTrCracc, aTolReached);

  indCurve   = DStr.AddCurve(tct2);
  anInterfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD, indCurve, indPoint1, aTrCracc->FirstParameter());
  anInterfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED, indCurve, indPoint2, aTrCracc->LastParameter());
  DStr.ChangeCurveInterferences(indCurve).Append(anInterfp1);
  DStr.ChangeCurveInterferences(indCurve).Append(anInterfp2);

  // interference of aTrCracc on the SurfData number anIndPrev

  anInterfc = ChFi3d_FilCurveInDS(indCurve, aSurfData->Surf(), aPCraccS, anOrSurf);
  DStr.ChangeSurfaceInterferences(aSurfData->Surf()).Append(anInterfc);
  aStripe->InDS(isFirst);

  // interference of aTrCracc on the SurfData number anInd
  if (anOrSD1 == anOrSD2)
  {
    anOrSurf = TopAbs::Reverse(anOrSurf);
  }

  anInterfc = ChFi3d_FilCurveInDS(indCurve, indSurf1, aPCurv1, anOrSurf);
  DStr.ChangeSurfaceInterferences(indSurf1).Append(anInterfc);

  // ---------------------------------------------------------------
  // storage of aCint1

  aCint1->D0(aCint1->FirstParameter(), aPext1);
  if (aPext1.Distance(aCP1onArc.Point()) <= aTol3d)
  {
    indPoint1 = indCP1onArc;
    indPoint2 = indPoint;
  }
  else
  {
    indPoint1 = indPoint;
    indPoint2 = indCP1onArc;
  }

  //  definition of the orientation of aCint1

  aCint1->D0(aCint1->FirstParameter(), aP1);
  aCint1->D0(aCint1->LastParameter(), aP2);
  aTrCracc->D0(aTrCracc->FirstParameter(), aP3);
  aTrCracc->D0(aTrCracc->LastParameter(), aP4);

  if (aP1.Distance(aP4) > aTol3d && aP2.Distance(aP3) > aTol3d)
  {
    anOrSurf = TopAbs::Reverse(anOrSurf);
  }

  TopOpeBRepDS_Curve aTCint1(aCint1, aTolex1);
  indCurve   = DStr.AddCurve(aTCint1);
  anInterfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD, indCurve, indPoint1, aCint1->FirstParameter());
  anInterfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED, indCurve, indPoint2, aCint1->LastParameter());
  DStr.ChangeCurveInterferences(indCurve).Append(anInterfp1);
  DStr.ChangeCurveInterferences(indCurve).Append(anInterfp2);

  // interference of aCint1 on the SurfData number anInd

  anInterfc = ChFi3d_FilCurveInDS(indCurve, indSurf1, aPCint12, anOrSurf);
  DStr.ChangeSurfaceInterferences(indSurf1).Append(anInterfc);

  // interference of aCint1 on aFace

  anOrFace = aFace.Orientation();

  if (anOrFace == anOrSD1)
  {
    anOrFace = TopAbs::Reverse(anOrSurf);
  }
  else
  {
    anOrFace = anOrSurf;
  }

  anInterfc = ChFi3d_FilCurveInDS(indCurve, indaFace, aPCint11, anOrFace);
  DStr.ChangeShapeInterferences(indaFace).Append(anInterfc);
  // ---------------------------------------------------------------
  // storage of aCline passing through aCP1onArc and aCP2NotonArc

  occ::handle<Geom_Curve> aTrCline =
    new Geom_TrimmedCurve(aCline, aCline->FirstParameter(), aCline->LastParameter());
  double             aTolerance = DStr.Curve(indLine).Tolerance();
  TopOpeBRepDS_Curve aTct3(aTrCline, aTolerance);

  indCurve = DStr.AddCurve(aTct3);

  aTrCline->D0(aTrCline->FirstParameter(), aPext1);

  if (aPext1.Distance(aCP1onArc.Point()) < aTol3d)
  {
    indPoint1 = indCP1onArc;
    indPoint2 = indCP2NotonArc;
  }
  else
  {
    indPoint1 = indCP2NotonArc;
    indPoint2 = indCP1onArc;
  }
  //  definition of the orientation of aTrCline

  aTrCline->D0(aTrCline->FirstParameter(), aP1);
  aTrCline->D0(aTrCline->LastParameter(), aP2);
  aCint1->D0(aCint1->FirstParameter(), aP3);
  aCint1->D0(aCint1->LastParameter(), aP4);

  if (aP1.Distance(aP4) > aTol3d && aP2.Distance(aP3) > aTol3d)
  {
    anOrSurf = TopAbs::Reverse(anOrSurf);
  }

  anInterfp1 = ChFi3d_FilPointInDS(TopAbs_FORWARD, indCurve, indPoint1, aTrCline->FirstParameter());
  anInterfp2 = ChFi3d_FilPointInDS(TopAbs_REVERSED, indCurve, indPoint2, aTrCline->LastParameter());
  DStr.ChangeCurveInterferences(indCurve).Append(anInterfp1);
  DStr.ChangeCurveInterferences(indCurve).Append(anInterfp2);

  // interference of aTrCline on the SurfData number anInd

  anInterfc = ChFi3d_FilCurveInDS(indCurve, indSurf1, aPClineOnSurf, anOrSurf);
  DStr.ChangeSurfaceInterferences(indSurf1).Append(anInterfc);

  // interference de ctlin par rapport a Fvoisin
  indShape = DStr.AddShape(aNeighborFace);
  anOrFace = aNeighborFace.Orientation();

  if (anOrFace == anOrSD1)
  {
    anOrFace = TopAbs::Reverse(anOrSurf);
  }
  else
  {
    anOrFace = anOrSurf;
  }

  anInterfc = ChFi3d_FilCurveInDS(indCurve, indShape, aPClineOnFace, anOrFace);
  DStr.ChangeShapeInterferences(indShape).Append(anInterfc);
}

//  Modified by Sergey KHROMOV - Thu Apr 11 12:23:40 2002 End

//==============================================================
// function : FindFace
// purpose  : attention it works only if there is only one common face
//           between P1,P2,V
//===========================================================

bool ChFi3d_Builder::FindFace(const TopoDS_Vertex&      V,
                              const ChFiDS_CommonPoint& P1,
                              const ChFiDS_CommonPoint& P2,
                              TopoDS_Face&              Fv) const
{
  TopoDS_Face Favoid;
  return FindFace(V, P1, P2, Fv, Favoid);
}

bool ChFi3d_Builder::FindFace(const TopoDS_Vertex&      V,
                              const ChFiDS_CommonPoint& P1,
                              const ChFiDS_CommonPoint& P2,
                              TopoDS_Face&              Fv,
                              const TopoDS_Face&        Favoid) const
{
  if (P1.IsVertex() || P2.IsVertex())
  {
#ifdef OCCT_DEBUG
    std::cout << "change of face on vertex" << std::endl;
#endif
  }
  if (!(P1.IsOnArc() && P2.IsOnArc()))
  {
    return false;
  }
  NCollection_List<TopoDS_Shape>::Iterator It, Jt;
  bool                                     Found = false;
  for (It.Initialize(myEFMap(P1.Arc())); It.More() && !Found; It.Next())
  {
    Fv = TopoDS::Face(It.Value());
    if (!Fv.IsSame(Favoid))
    {
      for (Jt.Initialize(myEFMap(P2.Arc())); Jt.More() && !Found; Jt.Next())
      {
        if (TopoDS::Face(Jt.Value()).IsSame(Fv))
        {
          Found = true;
        }
      }
    }
  }
#ifdef OCCT_DEBUG
  bool ContainsV = false;
  if (Found)
  {
    for (It.Initialize(myVFMap(V)); It.More(); It.Next())
    {
      if (TopoDS::Face(It.Value()).IsSame(Fv))
      {
        ContainsV = true;
        break;
      }
    }
  }
  if (!ContainsV)
  {
    std::cout << "FindFace : the extremity of the spine is not in the end face" << std::endl;
  }
#else
  (void)V; // avoid compiler warning on unused variable
#endif
  return Found;
}

//=======================================================================
// function : MoreSurfdata
// purpose  : detects if the intersection at end concerns several Surfdata
//=======================================================================
bool ChFi3d_Builder::MoreSurfdata(const int Index) const
{
  // intersection at end is created on several surfdata if :
  // - the number of surfdata concerning the vertex is more than 1.
  // - and if the last but one surfdata has one of commonpoints on one of
  // two arcs, which constitute the intersections of the face at end and of the fillet

  NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator It;
  It.Initialize(myVDataMap(Index));
  occ::handle<ChFiDS_Stripe>&                         stripe = It.ChangeValue();
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& SeqFil =
    stripe->ChangeSetOfSurfData()->ChangeSequence();
  const TopoDS_Vertex&          Vtx     = myVDataMap.FindKey(Index);
  int                           sens    = 0;
  int                           num     = ChFi3d_IndexOfSurfData(Vtx, stripe, sens);
  bool                          isfirst = (sens == 1);
  const int                     nbsurf  = stripe->SetOfSurfData()->Length();
  // the end is the first piece with a face on both sides: the pieces before it with none on a side
  // are the surplus ChFi3d_Purge leaves where the walk ran on past the spine end, which every
  // corner removes; read as the end, such a piece climbing a wall makes the previous one seem to
  // end on that wall's edges (an edge of a plate R0.5 between feet R1.5 of two bosses)
  const int aStep = isfirst ? 1 : -1;
  while (num + aStep >= 1 && num + aStep <= nbsurf
         && (SeqFil.Value(num)->IndexOfS1() == 0 || SeqFil.Value(num)->IndexOfS2() == 0))
  {
    num += aStep;
  }
  occ::handle<ChFiDS_SurfData>& Fd      = SeqFil.ChangeValue(num);
  ChFiDS_CommonPoint&           CV1     = Fd->ChangeVertex(isfirst, 1);
  ChFiDS_CommonPoint&           CV2     = Fd->ChangeVertex(isfirst, 2);

  int         num2;
  TopoDS_Face Fv;
  bool        inters, oksurf;
  // Fv is the face at end
  inters = FindFace(Vtx, CV1, CV2, Fv);
  num2   = num + aStep;

  oksurf = false;

  if (num2 >= 1 && num2 <= nbsurf && inters)
  {

    // determination of arc1 and arc2 intersection of the fillet and the face at end

    TopoDS_Edge                              arc1, arc2;
    NCollection_List<TopoDS_Shape>::Iterator ItE;
    bool                                     trouve = false;
    for (ItE.Initialize(myVEMap(Vtx)); ItE.More() && !trouve; ItE.Next())
    {
      arc1 = TopoDS::Edge(ItE.Value());
      if (containE(Fv, arc1))
      {
        trouve = true;
      }
    }
    trouve = false;
    for (ItE.Initialize(myVEMap(Vtx)); ItE.More() && !trouve; ItE.Next())
    {
      arc2 = TopoDS::Edge(ItE.Value());
      if (containE(Fv, arc2) && !arc2.IsSame(arc1))
      {
        trouve = true;
      }
    }

    occ::handle<ChFiDS_SurfData> Fd1 = SeqFil.ChangeValue(num2);
    ChFiDS_CommonPoint&          CV3 = Fd1->ChangeVertex(isfirst, 1);
    ChFiDS_CommonPoint&          CV4 = Fd1->ChangeVertex(isfirst, 2);

    if (CV3.IsOnArc())
    {
      if (CV3.Arc().IsSame(arc1))
      {
        if (CV1.Point().Distance(CV3.Point()) < 1.e-4)
        {
          oksurf = true;
        }
      }
      else if (CV3.Arc().IsSame(arc2))
      {
        if (CV2.Point().Distance(CV3.Point()) < 1.e-4)
        {
          oksurf = true;
        }
      }
    }

    if (CV4.IsOnArc())
    {
      if (CV1.Point().Distance(CV4.Point()) < 1.e-4)
      {
        oksurf = true;
      }
      else if (CV4.Arc().IsSame(arc2))
      {
        if (CV2.Point().Distance(CV4.Point()) < 1.e-4)
        {
          oksurf = true;
        }
      }
    }
  }
  return oksurf;
}

// Case of fillets on top with 4 edges, one of them is on the same geometry as the edgeof the fillet

void ChFi3d_Builder::IntersectMoreCorner(const int Index)
{
  TopOpeBRepDS_DataStructure& DStr = myDS->ChangeDS();

#ifdef OCCT_DEBUG
  OSD_Chronometer ch; // init perf pour PerformSetOfKPart
#endif
  // The fillet is returned,
  NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator StrIt;
  StrIt.Initialize(myVDataMap(Index));
  occ::handle<ChFiDS_Stripe>                          stripe = StrIt.Value();
  const occ::handle<ChFiDS_Spine>                     spine  = stripe->Spine();
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& SeqFil =
    stripe->ChangeSetOfSurfData()->ChangeSequence();
  // the top,
  const TopoDS_Vertex& Vtx = myVDataMap.FindKey(Index);
  // the SurfData concerned and its CommonPoints,
  int sens = 0;

  // Choose the proper SurfData
  int  num     = ChFi3d_IndexOfSurfData(Vtx, stripe, sens);
  bool isfirst = (sens == 1);
  if (isfirst)
  {
    for (; num < SeqFil.Length()
           && ((SeqFil.Value(num)->IndexOfS1() == 0) || (SeqFil.Value(num)->IndexOfS2() == 0));)
    {
      SeqFil.Remove(num); // The surplus is removed
    }
  }
  else
  {
    for (; num > 1
           && ((SeqFil.Value(num)->IndexOfS1() == 0) || (SeqFil.Value(num)->IndexOfS2() == 0));)
    {
      SeqFil.Remove(num); // The surplus is removed
      num--;
    }
  }

  occ::handle<ChFiDS_SurfData>& Fd  = SeqFil.ChangeValue(num);
  ChFiDS_CommonPoint&           CV1 = Fd->ChangeVertex(isfirst, 1);
  ChFiDS_CommonPoint&           CV2 = Fd->ChangeVertex(isfirst, 2);
  // To evaluate the cloud of new points.
  Bnd_Box box1, box2;

  // The cases of cap are processed separately from intersection.
  // ----------------------------------------------------------

  TopoDS_Face Fv, Fad, Fop, Fopbis;
  TopoDS_Edge Arcpiv, Arcprol, Arcspine, Arcprolbis;
  if (isfirst)
  {
    Arcspine = spine->Edges(1);
  }
  else
  {
    Arcspine = spine->Edges(spine->NbEdges());
  }
  TopAbs_Orientation               OArcprolbis = TopAbs_FORWARD;
  TopAbs_Orientation               OArcprolv = TopAbs_FORWARD, OArcprolop = TopAbs_FORWARD;
  int                              ICurve;
  occ::handle<BRepAdaptor_Surface> HBs  = new BRepAdaptor_Surface();
  occ::handle<BRepAdaptor_Surface> HBad = new BRepAdaptor_Surface();
  occ::handle<BRepAdaptor_Surface> HBop = new BRepAdaptor_Surface();
  BRepAdaptor_Surface&             Bs   = *HBs;
  BRepAdaptor_Surface&             Bad  = *HBad;
  BRepAdaptor_Surface&             Bop  = *HBop;
  occ::handle<Geom_Curve>          Cc;
  occ::handle<Geom2d_Curve>        Pc, Ps;
  double                           Ubid, Vbid; //,mu,Mu,mv,Mv;
  double                           Udeb = 0., Ufin = 0.;
  // gp_Pnt2d UVf1,UVl1,UVf2,UVl2;
  // double Du,Dv,Step;
  bool inters  = true;
  int  IFadArc = 1, IFopArc = 2;
  Fop = TopoDS::Face(DStr.Shape(Fd->Index(IFopArc)));
  TopExp_Explorer ex;

#ifdef OCCT_DEBUG
  ChFi3d_InitChron(ch); // init perf condition
#endif
  {
    if (!CV1.IsOnArc() && !CV2.IsOnArc())
    {
      throw Standard_Failure("Corner intersmore : no point on arc");
    }
    else if (CV1.IsOnArc() && CV2.IsOnArc())
    {
      bool sur2 = false;
      for (ex.Init(CV1.Arc(), TopAbs_VERTEX); ex.More(); ex.Next())
      {
        if (Vtx.IsSame(ex.Current()))
        {
          break;
        }
      }
      for (ex.Init(CV2.Arc(), TopAbs_VERTEX); ex.More(); ex.Next())
      {
        if (Vtx.IsSame(ex.Current()))
        {
          sur2 = true;
          break;
        }
      }
      if (sur2)
      {
        IFadArc = 2;
      }
    }
    else if (CV2.IsOnArc())
    {
      IFadArc = 2;
    }
    IFopArc = 3 - IFadArc;

    Arcpiv = Fd->Vertex(isfirst, IFadArc).Arc();
    Fad    = TopoDS::Face(DStr.Shape(Fd->Index(IFadArc)));
    Fop    = TopoDS::Face(DStr.Shape(Fd->Index(IFopArc)));
    NCollection_List<TopoDS_Shape>::Iterator It;
    // The face at end is returned without control of its unicity.
    for (It.Initialize(myEFMap(Arcpiv)); It.More(); It.Next())
    {
      if (!Fad.IsSame(It.Value()))
      {
        Fv = TopoDS::Face(It.Value());
        break;
      }
    }

    // does the face at end contain the Vertex ?
    bool isinface = false;
    for (ex.Init(Fv, TopAbs_VERTEX); ex.More(); ex.Next())
    {
      if (ex.Current().IsSame(Vtx))
      {
        isinface = true;
        break;
      }
    }
    if (!isinface)
    {
      IFadArc = 3 - IFadArc;
      IFopArc = 3 - IFopArc;
      Arcpiv  = Fd->Vertex(isfirst, IFadArc).Arc();
      Fad     = TopoDS::Face(DStr.Shape(Fd->Index(IFadArc)));
      Fop     = TopoDS::Face(DStr.Shape(Fd->Index(IFopArc)));
      // NCollection_List<TopoDS_Shape>::Iterator It;
      // The face at end is returned without control of its unicity.
      for (It.Initialize(myEFMap(Arcpiv)); It.More(); It.Next())
      {
        if (!Fad.IsSame(It.Value()))
        {
          Fv = TopoDS::Face(It.Value());
          break;
        }
      }
    }

    if (Fv.IsNull())
    {
      throw StdFail_NotDone("OneCorner : face at end is not found");
    }

    Fv.Orientation(TopAbs_FORWARD);
    Fad.Orientation(TopAbs_FORWARD);

    // In the same way the edge to be extended is returned.
    for (It.Initialize(myVEMap(Vtx)); It.More() && Arcprol.IsNull(); It.Next())
    {
      if (!Arcpiv.IsSame(It.Value()))
      {
        for (ex.Init(Fv, TopAbs_EDGE); ex.More(); ex.Next())
        {
          if (It.Value().IsSame(ex.Current()))
          {
            Arcprol   = TopoDS::Edge(It.Value());
            OArcprolv = ex.Current().Orientation();
            break;
          }
        }
      }
    }

    // Guard: Arcprol may be null if the loop above found no matching edge.
    if (Arcprol.IsNull())
    {
      throw StdFail_NotDone("IntersectMoreCorner: edge to be extended is not found");
    }

    // Fopbis is the face containing the trace of fillet CP.Arc() which of does not contain Vtx.
    // Normally Fobis is either the same as Fop (cylinder), or Fobis is G1 with Fop.
    Fopbis.Orientation(TopAbs_FORWARD);

    // Fop calls the 4th face non-used for the vertex
    cherche_face(myVFMap(Vtx), Arcprol, Fad, Fv, Fv, Fopbis);
    Fop.Orientation(TopAbs_FORWARD);
    for (ex.Init(Fopbis, TopAbs_EDGE); ex.More(); ex.Next())
    {
      if (Arcprol.IsSame(ex.Current()))
      {
        OArcprolop = ex.Current().Orientation();
        break;
      }
    }
    TopoDS_Face               FFv;
    double                    tol;
    int                       prol = 0;
    BRep_Builder              BRE;
    occ::handle<Geom_Surface> Sface;
    Sface = BRep_Tool::Surface(Fv);
    ChFi3d_ExtendSurface(Sface, prol);
    tol = BRep_Tool::Tolerance(Fv);
    BRE.MakeFace(FFv, Sface, tol);
    if (prol)
    {
      Bs.Initialize(FFv, false);
      DStr.SetNewSurface(Fv, Sface);
    }
    else
    {
      Bs.Initialize(Fv, false);
    }
    Bad.Initialize(Fad);
    Bop.Initialize(Fop);
  }
  // it is necessary to modify the CommonPoint
  // in the space and its parameter in FaceInterference.
  // So both of them are returned in references
  // non const. Attention the modifications are done behind
  // CV1,CV2,Fi1,Fi2.
  ChFiDS_CommonPoint&      CPopArc = Fd->ChangeVertex(isfirst, IFopArc);
  ChFiDS_FaceInterference& FiopArc = Fd->ChangeInterference(IFopArc);
  ChFiDS_CommonPoint&      CPadArc = Fd->ChangeVertex(isfirst, IFadArc);
  ChFiDS_FaceInterference& FiadArc = Fd->ChangeInterference(IFadArc);
  // the parameter of the vertex is initialized with the value
  // of its opposing vertex (point on arc).
  double                           wop = Fd->ChangeInterference(IFadArc).Parameter(isfirst);
  occ::handle<Geom_Curve>          c3df;
  occ::handle<GeomAdaptor_Surface> HGs =
    new GeomAdaptor_Surface(DStr.Surface(Fd->Surf()).Surface());
  gp_Pnt2d p2dbout;
  {

    // add here more or less restrictive criteria to
    // decide if the intersection with face is done at the
    // extended end or if there will be a cap on sharp end.
    c3df                              = DStr.Curve(FiopArc.LineIndex()).Curve();
    double                         uf = FiopArc.FirstParameter();
    double                         ul = FiopArc.LastParameter();
    occ::handle<GeomAdaptor_Curve> Hc3df;
    if (c3df->IsPeriodic())
    {
      Hc3df = new GeomAdaptor_Curve(c3df);
    }
    else
    {
      Hc3df = new GeomAdaptor_Curve(c3df, uf, ul);
    }
    inters = Update(HBs, Hc3df, FiopArc, CPopArc, p2dbout, isfirst, wop);
    //  Modified by Sergey KHROMOV - Fri Dec 21 18:08:27 2001 Begin
    //  if(!inters && BRep_Tool::Continuity(Arcprol,Fv,Fop) != GeomAbs_C0){
    if (!inters && ChFi3d::IsTangentFaces(Arcprol, Fv, Fop))
    {
      //  Modified by Sergey KHROMOV - Fri Dec 21 18:08:29 2001 End
      // Arcprol is an edge of tangency, ultimate adjustment by an extrema curve/curve is attempted.
      double                    ff, ll;
      occ::handle<Geom2d_Curve> gpcprol = BRep_Tool::CurveOnSurface(Arcprol, Fv, ff, ll);
      if (gpcprol.IsNull())
      {
        throw Standard_ConstructionError("Failed to get p-curve of edge");
      }
      occ::handle<Geom2dAdaptor_Curve> pcprol  = new Geom2dAdaptor_Curve(gpcprol);
      double                           partemp = BRep_Tool::Parameter(Vtx, Arcprol);
      inters =
        Update(HBs, pcprol, HGs, FiopArc, CPopArc, p2dbout, isfirst, partemp, wop, 10 * tolapp3d);
    }
    if (!inters)
    {
      inters = TouchAtEnd(HBs, Hc3df, FiopArc, CPopArc, p2dbout, isfirst, wop);
    }
    occ::handle<BRepAdaptor_Curve2d> pced = new BRepAdaptor_Curve2d();
    pced->Initialize(CPadArc.Arc(), Fv);
    Update(HBs, pced, HGs, FiadArc, CPadArc, isfirst);
  }
#ifdef OCCT_DEBUG
  ChFi3d_ResultChron(ch, t_same); // result perf condition if (same)
  ChFi3d_InitChron(ch);           // init perf condition if (inters)
#endif

  TopoDS_Edge                    edgecouture;
  bool                           couture, intcouture = false;
  double                         tolreached = tolapp3d;
  double                         par1 = 0., par2 = 0.;
  int                            indpt = 0, Icurv1 = 0, Icurv2 = 0;
  occ::handle<Geom_TrimmedCurve> curv1, curv2;
  occ::handle<Geom2d_Curve>      c2d1, c2d2;

  int Isurf = Fd->Surf();

  if (inters)
  {
    HGs                                = ChFi3d_BoundSurf(DStr, Fd, 1, 2);
    const ChFiDS_FaceInterference& Fi1 = Fd->InterferenceOnS1();
    const ChFiDS_FaceInterference& Fi2 = Fd->InterferenceOnS2();
    NCollection_Array1<double>     Pardeb(1, 4), Parfin(1, 4);
    gp_Pnt2d                       pfil1, pfac1, pfil2, pfac2;
    occ::handle<Geom2d_Curve>      Hc1, Hc2;
    if (IFopArc == 1)
    {
      pfac1 = p2dbout;
    }
    else
    {
      Hc1 = BRep_Tool::CurveOnSurface(CV1.Arc(), Fv, Ubid, Ubid);
      if (Hc1.IsNull())
      {
        throw Standard_ConstructionError("Failed to get p-curve of edge");
      }
      pfac1 = Hc1->Value(CV1.ParameterOnArc());
    }
    if (IFopArc == 2)
    {
      pfac2 = p2dbout;
    }
    else
    {
      Hc2 = BRep_Tool::CurveOnSurface(CV2.Arc(), Fv, Ubid, Ubid);
      if (Hc2.IsNull())
      {
        throw Standard_ConstructionError("Failed to get p-curve of edge");
      }
      pfac2 = Hc2->Value(CV2.ParameterOnArc());
    }
    if (Fi1.LineIndex() != 0)
    {
      pfil1 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(isfirst));
    }
    else
    {
      pfil1 = Fi1.PCurveOnSurf()->Value(Fi1.Parameter(!isfirst));
    }
    if (Fi2.LineIndex() != 0)
    {
      pfil2 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(isfirst));
    }
    else
    {
      pfil2 = Fi2.PCurveOnSurf()->Value(Fi2.Parameter(!isfirst));
    }
    ChFi3d_Recale(Bs, pfac1, pfac2, (IFadArc == 1));
    Pardeb(1) = pfil1.X();
    Pardeb(2) = pfil1.Y();
    Pardeb(3) = pfac1.X();
    Pardeb(4) = pfac1.Y();
    Parfin(1) = pfil2.X();
    Parfin(2) = pfil2.Y();
    Parfin(3) = pfac2.X();
    Parfin(4) = pfac2.Y();
    double uu1, uu2, vv1, vv2;
    ChFi3d_Boite(pfac1, pfac2, uu1, uu2, vv1, vv2);
    ChFi3d_BoundFac(Bs, uu1, uu2, vv1, vv2);

    if (!ChFi3d_ComputeCurves(HGs, HBs, Pardeb, Parfin, Cc, Ps, Pc, tolapp3d, tol2d, tolreached))
    {
      throw Standard_Failure("OneCorner : failed calculation intersection");
    }

    Udeb = Cc->FirstParameter();
    Ufin = Cc->LastParameter();

    // check if the curve has an intersection with sewing edge

    ChFi3d_Couture(Fv, couture, edgecouture);

    if (couture && !BRep_Tool::Degenerated(edgecouture))
    {

      // double Ubid,Vbid;
      occ::handle<Geom_Curve>        C     = BRep_Tool::Curve(edgecouture, Ubid, Vbid);
      occ::handle<Geom_TrimmedCurve> Ctrim = new Geom_TrimmedCurve(C, Ubid, Vbid);
      GeomAdaptor_Curve              cur1(Ctrim->BasisCurve());
      GeomAdaptor_Curve              cur2(Cc);
      Extrema_ExtCC                  extCC(cur1, cur2);
      // parallel extrema - a curve along the seam - hold no points and no crossing
      if (extCC.IsDone() && !extCC.IsParallel() && extCC.NbExt() != 0)
      {
        int    imin     = 0;
        double dist2min = RealLast();
        for (int i = 1; i <= extCC.NbExt(); i++)
        {
          if (extCC.SquareDistance(i) < dist2min)
          {
            dist2min = extCC.SquareDistance(i);
            imin     = i;
          }
        }
        if (dist2min <= Precision::SquareConfusion())
        {
          Extrema_POnCurv ponc1, ponc2;
          extCC.Points(imin, ponc1, ponc2);
          par1       = ponc1.Parameter();
          par2       = ponc2.Parameter();
          double Tol = 1.e-4;
          if (std::abs(par2 - Udeb) > Tol && std::abs(Ufin - par2) > Tol)
          {
            gp_Pnt             P1 = ponc1.Value();
            TopOpeBRepDS_Point tpoint(P1, Tol);
            indpt      = DStr.AddPoint(tpoint);
            intcouture = true;
            curv1      = new Geom_TrimmedCurve(Cc, Udeb, par2);
            curv2      = new Geom_TrimmedCurve(Cc, par2, Ufin);
            TopOpeBRepDS_Curve tcurv1(curv1, tolreached);
            TopOpeBRepDS_Curve tcurv2(curv2, tolreached);
            Icurv1 = DStr.AddCurve(tcurv1);
            Icurv2 = DStr.AddCurve(tcurv2);
          }
        }
      }
    }
  }

  else
  {
    throw Standard_NotImplemented("OneCorner : cap not written");
  }
  int                IShape = DStr.AddShape(Fv);
  TopAbs_Orientation Et     = TopAbs_FORWARD;
  if (IFadArc == 1)
  {
    TopExp_Explorer Exp;
    for (Exp.Init(Fv.Oriented(TopAbs_FORWARD), TopAbs_EDGE); Exp.More(); Exp.Next())
    {
      if (Exp.Current().IsSame(CV1.Arc()))
      {
        Et = TopAbs::Reverse(TopAbs::Compose(Exp.Current().Orientation(), CV1.TransitionOnArc()));
        break;
      }
    }
  }
  else
  {
    TopExp_Explorer Exp;
    for (Exp.Init(Fv.Oriented(TopAbs_FORWARD), TopAbs_EDGE); Exp.More(); Exp.Next())
    {
      if (Exp.Current().IsSame(CV2.Arc()))
      {
        Et = TopAbs::Compose(Exp.Current().Orientation(), CV2.TransitionOnArc());
        break;
      }
    }

    //
  }

#ifdef OCCT_DEBUG
  ChFi3d_ResultChron(ch, t_inter); // result perf condition if (inter)
  ChFi3d_InitChron(ch);            // init perf condition  if ( inters)
#endif

  stripe->SetIndexPoint(ChFi3d_IndexPointInDS(CV1, DStr), isfirst, 1);
  stripe->SetIndexPoint(ChFi3d_IndexPointInDS(CV2, DStr), isfirst, 2);

  if (!intcouture)
  {
    // there is no intersection with edge of sewing
    // curve Cc is stored in the stripe
    // the storage in the DS is done by FILDS.

    TopOpeBRepDS_Curve Tc(Cc, tolreached);
    ICurve = DStr.AddCurve(Tc);
    occ::handle<TopOpeBRepDS_SurfaceCurveInterference> Interfc =
      ChFi3d_FilCurveInDS(ICurve, IShape, Pc, Et);
    DStr.ChangeShapeInterferences(IShape).Append(Interfc);
    stripe->ChangePCurve(isfirst) = Ps;
    stripe->SetCurve(ICurve, isfirst);
    stripe->SetParameters(isfirst, Udeb, Ufin);
  }
  else
  {
    // curves curv1 and curv2 are stored in the DS
    // these curves are not reconstructed by FILDS as
    // stripe->InDS(isfirst) is placed;

    // interferences of curv1 and curv2 on Fv
    ComputeCurve2d(curv1, Fv, c2d1);
    occ::handle<TopOpeBRepDS_SurfaceCurveInterference> InterFv;
    InterFv = ChFi3d_FilCurveInDS(Icurv1, IShape, c2d1, Et);
    DStr.ChangeShapeInterferences(IShape).Append(InterFv);
    ComputeCurve2d(curv2, Fv, c2d2);
    InterFv = ChFi3d_FilCurveInDS(Icurv2, IShape, c2d2, Et);
    DStr.ChangeShapeInterferences(IShape).Append(InterFv);
    // interferences of curv1 and curv2 on Isurf
    if (Fd->Orientation() == Fv.Orientation())
    {
      Et = TopAbs::Reverse(Et);
    }
    c2d1    = new Geom2d_TrimmedCurve(Ps, Udeb, par2);
    InterFv = ChFi3d_FilCurveInDS(Icurv1, Isurf, c2d1, Et);
    DStr.ChangeSurfaceInterferences(Isurf).Append(InterFv);
    c2d2    = new Geom2d_TrimmedCurve(Ps, par2, Ufin);
    InterFv = ChFi3d_FilCurveInDS(Icurv2, Isurf, c2d2, Et);
    DStr.ChangeSurfaceInterferences(Isurf).Append(InterFv);

    // limitation of the sewing edge
    int                                              Iarc = DStr.AddShape(edgecouture);
    occ::handle<TopOpeBRepDS_CurvePointInterference> Interfedge;
    TopAbs_Orientation                               ori;
    TopoDS_Vertex                                    Vdeb, Vfin;
    Vdeb = TopExp::FirstVertex(edgecouture);
    Vfin = TopExp::LastVertex(edgecouture);
    double pard, parf;
    pard = BRep_Tool::Parameter(Vdeb, edgecouture);
    parf = BRep_Tool::Parameter(Vfin, edgecouture);
    if (std::abs(par1 - pard) < std::abs(parf - par1))
    {
      ori = TopAbs_FORWARD;
    }
    else
    {
      ori = TopAbs_REVERSED;
    }
    Interfedge = ChFi3d_FilPointInDS(ori, Iarc, indpt, par1);
    DStr.ChangeShapeInterferences(Iarc).Append(Interfedge);

    // creation of CurveInterferences from Icurv1 and Icurv2
    stripe->InDS(isfirst);
    int                                              ind1 = stripe->IndexPoint(isfirst, 1);
    int                                              ind2 = stripe->IndexPoint(isfirst, 2);
    occ::handle<TopOpeBRepDS_CurvePointInterference> interfprol =
      ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv1, ind1, Udeb);
    DStr.ChangeCurveInterferences(Icurv1).Append(interfprol);
    interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv1, indpt, par2);
    DStr.ChangeCurveInterferences(Icurv1).Append(interfprol);
    interfprol = ChFi3d_FilPointInDS(TopAbs_FORWARD, Icurv2, indpt, par2);
    DStr.ChangeCurveInterferences(Icurv2).Append(interfprol);
    interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, Icurv2, ind2, Ufin);
    DStr.ChangeCurveInterferences(Icurv2).Append(interfprol);
  }

  ChFi3d_EnlargeBox(HBs, Pc, Udeb, Ufin, box1, box2);

  if (inters)
  {
    //

    // The small end of curve missing for the extension
    // of the face at end and the limitation of the opposing face is added.

    // Above all the points cut the points with the edge of the spine.
    int                IArcspine = DStr.AddShape(Arcspine);
    int                IVtx      = DStr.AddShape(Vtx);
    TopAbs_Orientation OVtx2     = TopAbs_FORWARD;
    TopAbs_Orientation OVtx      = TopAbs_FORWARD;
    for (ex.Init(Arcspine.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); ex.More(); ex.Next())
    {
      if (Vtx.IsSame(ex.Current()))
      {
        OVtx = ex.Current().Orientation();
        break;
      }
    }
    OVtx                                                    = TopAbs::Reverse(OVtx);
    double                                           parVtx = BRep_Tool::Parameter(Vtx, Arcspine);
    occ::handle<TopOpeBRepDS_CurvePointInterference> interfv =
      ChFi3d_FilVertexInDS(OVtx, IArcspine, IVtx, parVtx);
    DStr.ChangeShapeInterferences(IArcspine).Append(interfv);

    // Modif of lvt to find the suite of Arcprol in the other face
    {
      NCollection_List<TopoDS_Shape>::Iterator It;
      for (It.Initialize(myVEMap(Vtx)); It.More(); It.Next())
      {
        if (!(Arcprol.IsSame(It.Value()) || Arcspine.IsSame(It.Value())
              || Arcpiv.IsSame(It.Value())))
        {
          Arcprolbis = TopoDS::Edge(It.Value());
          break;
        }
      }
    }
    // end of modif

    // Guard: Arcprolbis may be null if myVEMap(Vtx) contained only
    // Arcprol, Arcspine, and Arcpiv (e.g. when topology maps carry stale
    // data from shared TShape pointers after prior operations).
    if (Arcprolbis.IsNull())
    {
      throw Standard_ConstructionError(
        "IntersectMoreCorner: continuation edge (Arcprolbis) is not found");
    }

    // Now the missing curves are constructed.
    for (ex.Init(Arcprolbis.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); ex.More(); ex.Next())
    {
      if (Vtx.IsSame(ex.Current()))
      {
        OVtx2 = ex.Current().Orientation();
        break;
      }
    }
    for (ex.Init(Arcprol.Oriented(TopAbs_FORWARD), TopAbs_VERTEX); ex.More(); ex.Next())
    {
      if (Vtx.IsSame(ex.Current()))
      {
        OVtx = ex.Current().Orientation();
        break;
      }
    }
    // it is checked if Fop has a sewing edge

    //     TopoDS_Edge edgecouture;
    //     bool couture;
    ChFi3d_Couture(Fop, couture, edgecouture);
    occ::handle<Geom2d_Curve> Hc;
    //    parVtx = BRep_Tool::Parameter(Vtx,Arcprol);
    const ChFiDS_FaceInterference& Fiop = Fd->Interference(IFopArc);
    gp_Pnt2d                       pop1, pop2, pv1, pv2;
    // deb modif
    parVtx = BRep_Tool::Parameter(Vtx, Arcprolbis);
    //  Modified by skv - Thu Aug 21 11:55:58 2008 OCC20222 Begin
    //    if(Fop.IsSame(Fopbis)) OArcprolbis = OArcprolop;
    //    else OArcprolbis = Arcprolbis.Orientation();
    if (Fop.IsSame(Fopbis))
    {
      OArcprolbis = OArcprolop;
    }
    else
    {
      for (ex.Init(Fop, TopAbs_EDGE); ex.More(); ex.Next())
      {
        if (Arcprolbis.IsSame(ex.Current()))
        {
          OArcprolbis = ex.Current().Orientation();
          break;
        }
      }
    }
    //  Modified by skv - Thu Aug 21 11:55:58 2008 OCC20222 End
    // fin modif
    Hc = BRep_Tool::CurveOnSurface(Arcprolbis, Fop, Ubid, Ubid);
    if (Hc.IsNull())
    {
      throw Standard_ConstructionError("Failed to get p-curve of edge");
    }
    pop1 = Hc->Value(parVtx);
    pop2 = Fiop.PCurveOnFace()->Value(Fiop.Parameter(isfirst));
    // the end of the edge on Fop taken on the turn of the period the line of contact ends on: on a round face over
    // more than a period the vertex stands at u 0 and at 2 pi, and the piece added from u 0 left a ring of the wall
    // under the rounding in the face (31.42 mm^2 too much at R1 on a boss R5)
    ChFi3d_Recale(Bop, pop1, pop2, false);
    Hc   = BRep_Tool::CurveOnSurface(Arcprol, Fv, Ubid, Ubid);
    if (Hc.IsNull())
    {
      throw Standard_ConstructionError("Failed to get p-curve of edge");
    }
    // modif
    parVtx = BRep_Tool::Parameter(Vtx, Arcprol);
    // fin modif
    pv1 = Hc->Value(parVtx);
    pv2 = p2dbout;
    ChFi3d_Recale(Bs, pv1, pv2, true);
    NCollection_Array1<double> Pardeb(1, 4), Parfin(1, 4);
    Pardeb(1) = pop1.X();
    Pardeb(2) = pop1.Y();
    Pardeb(3) = pv1.X();
    Pardeb(4) = pv1.Y();
    Parfin(1) = pop2.X();
    Parfin(2) = pop2.Y();
    Parfin(3) = pv2.X();
    Parfin(4) = pv2.Y();
    double uu1, uu2, vv1, vv2;
    ChFi3d_Boite(pv1, pv2, uu1, uu2, vv1, vv2);
    ChFi3d_BoundFac(Bs, uu1, uu2, vv1, vv2);
    ChFi3d_Boite(pop1, pop2, uu1, uu2, vv1, vv2);
    ChFi3d_BoundFac(Bop, uu1, uu2, vv1, vv2);

    occ::handle<Geom_Curve>   zob3d;
    occ::handle<Geom2d_Curve> zob2dop, zob2dv;
    //    double tolreached;
    if (!ChFi3d_ComputeCurves(HBop,
                              HBs,
                              Pardeb,
                              Parfin,
                              zob3d,
                              zob2dop,
                              zob2dv,
                              tolapp3d,
                              tol2d,
                              tolreached))
    {
      throw Standard_Failure("OneCorner : echec calcul intersection");
    }

    Udeb = zob3d->FirstParameter();
    Ufin = zob3d->LastParameter();
    TopOpeBRepDS_Curve Zob(zob3d, tolreached);
    int                IZob = DStr.AddCurve(Zob);

    // it is not determined if the curve has an intersection with the sewing edge

    {
      Et = TopAbs::Reverse(TopAbs::Compose(OVtx, OArcprolv));
      int                                                Iop = DStr.AddShape(Fop);
      occ::handle<TopOpeBRepDS_SurfaceCurveInterference> InterFv =
        ChFi3d_FilCurveInDS(IZob, IShape, zob2dv, Et);
      DStr.ChangeShapeInterferences(IShape).Append(InterFv);
      // OVtx = TopAbs::Reverse(OVtx);
      //  Modified by skv - Thu Aug 21 11:55:58 2008 OCC20222 Begin
      //      Et = TopAbs::Reverse(TopAbs::Compose(OVtx,OArcprolbis));
      Et = TopAbs::Reverse(TopAbs::Compose(OVtx2, OArcprolbis));
      //  Modified by skv - Thu Aug 21 11:55:58 2008 OCC20222 End
      // OVtx = TopAbs::Reverse(OVtx);
      //      Et = TopAbs::Reverse(Et);
      occ::handle<TopOpeBRepDS_SurfaceCurveInterference> Interfop =
        ChFi3d_FilCurveInDS(IZob, Iop, zob2dop, Et);
      DStr.ChangeShapeInterferences(Iop).Append(Interfop);
      occ::handle<TopOpeBRepDS_CurvePointInterference> interfprol =
        ChFi3d_FilVertexInDS(TopAbs_FORWARD, IZob, IVtx, Udeb);
      DStr.ChangeCurveInterferences(IZob).Append(interfprol);
      int icc    = stripe->IndexPoint(isfirst, IFopArc);
      interfprol = ChFi3d_FilPointInDS(TopAbs_REVERSED, IZob, icc, Ufin);
      DStr.ChangeCurveInterferences(IZob).Append(interfprol);
    }
  }
  ChFi3d_EnlargeBox(DStr, stripe, Fd, box1, box2, isfirst);
  if (CV1.IsOnArc())
  {
    ChFi3d_EnlargeBox(CV1.Arc(), myEFMap(CV1.Arc()), CV1.ParameterOnArc(), box1);
  }
  if (CV2.IsOnArc())
  {
    ChFi3d_EnlargeBox(CV2.Arc(), myEFMap(CV2.Arc()), CV2.ParameterOnArc(), box2);
  }
  if (!CV1.IsVertex())
  {
    ChFi3d_SetPointTolerance(DStr, box1, stripe->IndexPoint(isfirst, 1));
  }
  if (!CV2.IsVertex())
  {
    ChFi3d_SetPointTolerance(DStr, box2, stripe->IndexPoint(isfirst, 2));
  }

#ifdef OCCT_DEBUG
  ChFi3d_ResultChron(ch, t_sameinter); // result perf condition if (same &&inter)
#endif
}

//=======================================================================
// function : CutAtSeamOnTangentEnd
// purpose  : AN END OF A STRIPE RUN ON PAST THE SEAM OF ITS ROUND FACE, laid out in two pieces at
// the seam. A boss
//            standing on the round corner of a plate, its seam where the root of the boss runs on
//            to end against the flat side: the stripe was carried over the seam uncut and the wall
//            of the boss above the rounding was lost (a body BRepCheck refuses, 413 mm^3 short at
//            R1). The near piece runs from the section of the vertex to the seam on the round face
//            and has no line on the face the stripe leaves; the far piece, the stripe as laid,
//            meets the near piece at the seam; the corner (PerformOneCorner) ends the near piece
//            against the face at end. Either end of the stripe, the near piece before the far one
//            at the first, after it at the last.
//=======================================================================

static void CutOneEnd(TopOpeBRepDS_DataStructure&       DStr,
                      const occ::handle<ChFiDS_Stripe>& st,
                      const bool                        isfirst)
{
  const occ::handle<ChFiDS_Spine>& sp = st->Spine();
  if ((isfirst ? sp->FirstStatus() : sp->LastStatus()) != ChFiDS_OnSame)
  {
    return;
  }
  NCollection_Sequence<occ::handle<ChFiDS_SurfData>>& seq =
    st->ChangeSetOfSurfData()->ChangeSequence();
  // the pieces at the end with no face on a side are the surplus the corner removes too: passed
  // over here, and taken out only when the end is cut - the other ways of ending a stripe read them
  const auto atEnd   = [&](const int k) { return isfirst ? seq(1 + k) : seq(seq.Length() - k); };
  int        surplus = 0;
  while (surplus < seq.Length() - 1
         && (atEnd(surplus)->IndexOfS1() == 0 || atEnd(surplus)->IndexOfS2() == 0))
  {
    surplus++;
  }
  if (seq.IsEmpty())
  {
    return;
  }
  occ::handle<ChFiDS_SurfData> fd = atEnd(surplus);
  // the round face on the side not ending on an arc, the stripe leaving the face on the other at an
  // arc
  int iop = 0;
  for (int side = 1; side <= 2 && iop == 0; side++)
  {
    if (fd->Vertex(isfirst, 3 - side).IsOnArc() && !fd->Vertex(isfirst, side).IsOnArc())
    {
      iop = side;
    }
  }
  if (iop == 0)
  {
    return;
  }
  const int                       iad = 3 - iop;
  const TopoDS_Face               fop = TopoDS::Face(DStr.Shape(fd->Index(iop)));
  TopLoc_Location                 fopAt;
  const occ::handle<Geom_Surface> fopSurf = BRep_Tool::Surface(fop, fopAt);
  if (fopSurf.IsNull() || !fopSurf->IsUPeriodic())
  {
    return;
  }
  const occ::handle<Geom_Surface> surf = DStr.Surface(fd->Surf()).Surface();
  const ChFiDS_FaceInterference&  fiop = fd->Interference(iop);
  const ChFiDS_FaceInterference&  fiad = fd->Interference(iad);
  occ::handle<Geom_Curve>         cop  = DStr.Curve(fiop.LineIndex()).Curve();
  occ::handle<Geom_TrimmedCurve>  tc   = occ::down_cast<Geom_TrimmedCurve>(cop);
  if (!tc.IsNull())
  {
    cop = tc->BasisCurve();
  }
  if (cop.IsNull() || !cop->IsPeriodic())
  {
    return;
  }
  GeomAPI_ProjectPointOnCurve onContact(
    BRep_Tool::Pnt(isfirst ? sp->FirstVertex() : sp->LastVertex()),
    cop);
  if (onContact.NbPoints() == 0)
  {
    return;
  }
  const double per = cop->Period();
  const double end = fiop.Parameter(isfirst);
  const double eps = 1.e-7 * per;
  // the section of the vertex taken a whole number of periods over to just past the end, outward
  const double exitAt   = fiad.Parameter(isfirst);
  const double outward = (onContact.LowerDistanceParameter() - end) * (isfirst ? -1. : 1.);
  const double ahead   = std::fmod(std::fmod(outward, per) + per, per);
  const bool   atVertex = ahead <= eps || per - ahead <= eps;
  double       u0, u1, v0, v1;
  BRepTools::UVBounds(fop, u0, u1, v0, v1);
  const occ::handle<Geom2d_Curve>& onFace = fiop.PCurveOnFace();
  const auto                       uAt    = [&](const double t) { return onFace->Value(t).X(); };
  // the seam at the vertex: the line on Fop ends at the section of the vertex, on a bound of the
  // face, and the stripe leaves the face at end short of it (the seam of a boss pushed from a
  // circle standing on the vertex of its root: the line ending at 4.2487 with the exit at 3.6631) -
  // the run on past the vertex, as long as the exit stands short of it, lies over the seam and is
  // laid there as the near piece
  // the exit inward of the end, within half a turn (atVertex holds a whole number of turns over)
  const bool seamAtVertex = (end - exitAt) * (isfirst ? -1. : 1.) > eps
                            && std::abs(end - exitAt) < 0.5 * per && atVertex
                            && (std::abs(uAt(end) - u0) <= Precision::PConfusion()
                                || std::abs(uAt(end) - u1) <= Precision::PConfusion());
  // otherwise only a stripe whose line on Fop ends where it leaves the face at end - the run on not
  // laid yet: one laid already reaches past the exit (its line from -5.82 or -3.61 with the exit at
  // 0.43) and is left as it is
  if (!seamAtVertex && (std::abs(end - exitAt) > eps || atVertex))
  {
    return;
  }
  const double run = std::abs(end - exitAt);
  const double wv =
    seamAtVertex ? (isfirst ? end - run : end + run) : (isfirst ? end - ahead : end + ahead);
  const double tex = seamAtVertex ? exitAt : end;
  double       ws  = end;
  if (!seamAtVertex)
  {
    // the seam: where the line on Fop between the section and the exit leaves the bounds of the
    // face
    const double ua = uAt(wv);
    const double ub = uAt(tex);
    const double bound =
      (ua < u0 - Precision::PConfusion() || ub < u0 - Precision::PConfusion()) ? u0 : u1;
    if (!((ua - bound) * (ub - bound) < 0.))
    {
      return;
    }
    double lo = wv, hi = tex;
    for (int k = 0; k < 80; k++)
    {
      const double m = 0.5 * (lo + hi);
      if ((uAt(lo) - bound) * (uAt(m) - bound) <= 0.)
      {
        hi = m;
      }
      else
      {
        lo = m;
      }
    }
    ws = 0.5 * (lo + hi);
  }
  const gp_Pnt2d atWs = fiop.PCurveOnSurf()->Value(ws);
  const gp_Pnt   ps   = surf->Value(atWs.X(), atWs.Y());
  TopoDS_Edge    seam;
  double         parSeam = 0.;
  for (TopExp_Explorer ex(fop, TopAbs_EDGE); ex.More() && seam.IsNull(); ex.Next())
  {
    const TopoDS_Edge& e = TopoDS::Edge(ex.Current());
    if (!BRep_Tool::IsClosed(e, fop))
    {
      continue;
    }
    // a seam runs across the period, along v: a face merged over more than a period also holds a
    // closed edge along u, where its two turns meet, which is no seam
    double                    pf, pl;
    occ::handle<Geom2d_Curve> pc = BRep_Tool::CurveOnSurface(e, fop, pf, pl);
    if (pc.IsNull() || std::abs(pc->Value(pf).X() - pc->Value(pl).X()) > Precision::PConfusion())
    {
      continue;
    }
    double                  f, l;
    occ::handle<Geom_Curve> c = BRep_Tool::Curve(e, f, l);
    if (c.IsNull())
    {
      continue;
    }
    GeomAPI_ProjectPointOnCurve onSeam(ps, c, f - 10., l + 10.);
    if (onSeam.NbPoints() > 0 && onSeam.LowerDistance() < 1.e-6)
    {
      seam    = e;
      parSeam = onSeam.LowerDistanceParameter();
    }
  }
  if (seam.IsNull())
  {
    return;
  }
  const gp_Pnt2d pvOnSurf = fiop.PCurveOnSurf()->Value(wv);
  const gp_Pnt   pv       = surf->Value(pvOnSurf.X(), pvOnSurf.Y());
  // the near piece: a copy of the stripe's surface, its line on Fop between the section and the
  // seam - moved a period into the bounds of the face - and no line on the face it leaves, the exit
  // as both ends there
  occ::handle<ChFiDS_SurfData> near = new ChFiDS_SurfData();
  const TopOpeBRepDS_Surface&  tos  = DStr.Surface(fd->Surf());
  near->ChangeSurf(DStr.AddSurface(
    TopOpeBRepDS_Surface(occ::down_cast<Geom_Surface>(tos.Surface()->Copy()), tos.Tolerance())));
  near->ChangeOrientation() = fd->Orientation();
  near->ChangeIndexOfS1(fd->IndexOfS1());
  near->ChangeIndexOfS2(fd->IndexOfS2());
  ChFiDS_FaceInterference a = fiop;
  {
    const TopOpeBRepDS_Curve& toc = DStr.Curve(fiop.LineIndex());
    a.SetLineIndex(DStr.AddCurve(
      TopOpeBRepDS_Curve(occ::down_cast<Geom_Curve>(toc.Curve()->Copy()), toc.Tolerance())));
    a.ChangePCurveOnFace() = occ::down_cast<Geom2d_Curve>(fiop.PCurveOnFace()->Copy());
    a.ChangePCurveOnSurf() = occ::down_cast<Geom2d_Curve>(fiop.PCurveOnSurf()->Copy());
    double       shift     = 0.;
    const double um        = uAt(0.5 * (wv + ws));
    while (um + shift < u0 - Precision::PConfusion())
    {
      shift += per;
    }
    while (um + shift > u1 + Precision::PConfusion())
    {
      shift -= per;
    }
    if (shift != 0.)
    {
      a.ChangePCurveOnFace()->Translate(gp_Vec2d(shift, 0.));
    }
    a.SetFirstParameter(isfirst ? wv : ws);
    a.SetLastParameter(isfirst ? ws : wv);
  }
  near->ChangeInterference(iop) = a;
  ChFiDS_FaceInterference b     = fiad;
  b.ChangePCurveOnFace()        = occ::down_cast<Geom2d_Curve>(fiad.PCurveOnFace()->Copy());
  b.ChangePCurveOnSurf()        = occ::down_cast<Geom2d_Curve>(fiad.PCurveOnSurf()->Copy());
  b.SetLineIndex(0);
  b.SetFirstParameter(tex);
  b.SetLastParameter(tex);
  near->ChangeInterference(iad) = b;
  const double tolArc           = Precision::PIntersection();
  const gp_Pnt exit             = fd->Vertex(isfirst, iad).Point();
  // at the vertex: the section on Fop, the exit on its arc on the face left
  near->ChangeVertex(isfirst, iop).Reset();
  near->ChangeVertex(isfirst, iop).SetPoint(pv);
  near->ChangeVertex(isfirst, iad) = fd->Vertex(isfirst, iad);
  // at the junction: the seam on Fop; the exit is no point on an arc there, else the joint would
  // follow the tangents of the arcs (0.245)
  near->ChangeVertex(!isfirst, iop).Reset();
  near->ChangeVertex(!isfirst, iop).SetPoint(ps);
  near->ChangeVertex(!isfirst, iop).SetArc(tolArc, seam, parSeam, TopAbs_FORWARD);
  near->ChangeVertex(!isfirst, iad).Reset();
  near->ChangeVertex(!isfirst, iad).SetPoint(exit);
  // the far piece ends at the seam
  if (isfirst)
  {
    fd->ChangeInterference(iop).SetFirstParameter(ws);
  }
  else
  {
    fd->ChangeInterference(iop).SetLastParameter(ws);
  }
  fd->ChangeVertex(isfirst, iop).Reset();
  fd->ChangeVertex(isfirst, iop).SetPoint(ps);
  fd->ChangeVertex(isfirst, iop).SetArc(tolArc, seam, parSeam, TopAbs_FORWARD);
  if (isfirst)
  {
    const double spV = sp->FirstParameter(1);
    if (seamAtVertex)
    {
      // the far piece as it is, the near one from the vertex on to it: within the spine
      near->FirstSpineParam(spV);
      near->LastSpineParam(fd->FirstSpineParam());
    }
    else
    {
      const double spS = spV + (ws - wv) / (tex - wv) * (fd->FirstSpineParam() - spV);
      near->FirstSpineParam(spV);
      near->LastSpineParam(spS);
      fd->FirstSpineParam(spS);
    }
    if (surplus > 0)
    {
      seq.Remove(1, surplus);
    }
    seq.Prepend(near);
  }
  else
  {
    const double spV = sp->LastParameter(sp->NbEdges());
    if (seamAtVertex)
    {
      near->FirstSpineParam(fd->LastSpineParam());
      near->LastSpineParam(spV);
    }
    else
    {
      const double spS = spV - (wv - ws) / (wv - tex) * (spV - fd->LastSpineParam());
      near->FirstSpineParam(spS);
      near->LastSpineParam(spV);
      fd->LastSpineParam(spS);
    }
    if (surplus > 0)
    {
      seq.Remove(seq.Length() - surplus + 1, seq.Length());
    }
    seq.Append(near);
  }
}

void ChFi3d_Builder::CutAtSeamOnTangentEnd()
{
  TopOpeBRepDS_DataStructure& DStr = myDS->ChangeDS();
  for (NCollection_List<occ::handle<ChFiDS_Stripe>>::Iterator it(myListStripe); it.More();
       it.Next())
  {
    const occ::handle<ChFiDS_Stripe>& st = it.Value();
    if (st->Spine().IsNull() || st->SetOfSurfData().IsNull())
    {
      continue;
    }
    CutOneEnd(DStr, st, true);
    CutOneEnd(DStr, st, false);
  }
}
