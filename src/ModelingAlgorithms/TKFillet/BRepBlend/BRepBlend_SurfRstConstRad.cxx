// Created on: 1997-02-10
// Created by: Jacques GOUSSARD
// Copyright (c) 1997-1999 Matra Datavision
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
#include <Blend_Point.hxx>
#include <BlendFunc.hxx>
#include <BRepBlend_SurfRstConstRad.hxx>

#include <BlendFunc_NormalJet.hxx>
#include <ElCLib.hxx>
#include <GeomFill.hxx>
#include <gp_Circ.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>
#include <math_Gauss.hxx>
#include <math_Matrix.hxx>
#include <math_SVD.hxx>
#include <Precision.hxx>
#include <Standard_DomainError.hxx>
#include <Standard_NotImplemented.hxx>

namespace
{
//! The share of the radius under which the gap between the points of a section on the face and on
//! the edge is a section pinched to a point. A rounding running out along an edge to the vertex
//! where the edge touches the face narrows to 1e-4 there, and the deflection of the walk on the
//! edge (CheckDeflectionOnRst) normalises a direction of no length as the width goes to nothing
//! (R0.5 to R3 of a foot along the top edge of a side tangent to its boss). 5e-3 R is 2.5e-3 at
//! R0.5 and 1.5e-2 at R3, above that width, and some three hundred times under the width of a
//! section rolling on an edge that does not run out (R sqrt 2 at a right angle).
constexpr double PINCHED_SHARE = 5.e-3;
//! The sine of the angle between the ball's radius to its point on the edge and the normal of the
//! face of the edge under which the section is at its fold, taken without a tangent of its own when
//! the walk is set so (Fold::WithoutTangent: the top edge of a side slanted to a support): the
//! system is singular there (math_Gauss fails, the SVD gives a false tangent). With 1e-2 the table
//! of sides at 0 to 60 deg and R1, R2, R4 comes to the fold and builds within 0.01 of the
//! quadrature; without it R1 at 20 deg and R4 at 37 deg fail.
constexpr double FOLD = 1.e-2;
} // namespace

#define Eps 1.e-15

static void t3dto2d(double& a, double& b, const gp_Vec& A, const gp_Vec& B, const gp_Vec& C)
{
  double AB   = A.Dot(B);
  double AC   = A.Dot(C);
  double BC   = B.Dot(C);
  double BB   = B.Dot(B);
  double CC   = C.Dot(C);
  double deno = (BB * CC - BC * BC);
  a           = (AB * CC - AC * BC) / deno;
  b           = (AC * BB - AB * BC) / deno;
}

namespace
{
using BlendFunc_NormalJet::CirclePlane;
using BlendFunc_NormalJet::CirclePlaneOf;
using BlendFunc_NormalJet::NormalJet;
using BlendFunc_NormalJet::UnitNormalOf;

//! THE BALL OF A POINT OF THE WALK ROLLED ON A SURFACE AND AN EDGE: the contact P on the surface,
//! the point Q of the edge, the centre C = P + r n on the unit normal of the surface (n = -N / |N|,
//! r the radius signed as the sides ask), and what their derivatives are made of. The ball passes
//! through Q, the point of the edge nearest its centre (the edge stands outside the ball), and the
//! middle of P and Q lies in the plane normal to the guide; the circle of the section lies in the
//! plane of the radii C->P and C->Q (a circle in the plane of the guide through P and Q, its centre
//! on the normal projected into that plane, cuts the edge into the ball where the normal leans
//! along the guide: by 2.07e-2 mm at R3 on the foot of a ball R10 run onto the edge of the plate).
struct BallAt
{
  gp_Pnt    P, Q, C;
  gp_Vec    Su, Sv, T, K;
  NormalJet Jet;
  gp_Vec    Nu, Nv; //!< the derivatives of n in u and v
  gp_Vec    Cu, Cv; //!< the derivatives of C in u and v
  gp_Vec    V;      //!< Q -> C
  double    TNorm = 1.;
};

//! The ball at X = (u, v, w) of theSurf and theRst, of radius theRay.
BallAt BallOf(const occ::handle<Adaptor3d_Surface>& theSurf,
              const Adaptor3d_CurveOnSurface&       theRst,
              const math_Vector&                    X,
              const double                          theRay)
{
  BallAt b;
  gp_Vec aSuu, aSvv, aSuv;
  theSurf->D2(X(1), X(2), b.P, b.Su, b.Sv, aSuu, aSvv, aSuv);
  theRst.D2(X(3), b.Q, b.T, b.K);
  b.Jet           = UnitNormalOf(b.Su.Crossed(b.Sv));
  b.Nu            = b.Jet.Along(aSuu.Crossed(b.Sv) + b.Su.Crossed(aSuv));
  b.Nv            = b.Jet.Along(aSuv.Crossed(b.Sv) + b.Su.Crossed(aSvv));
  b.C             = b.P.Translated(b.Jet.Normal * theRay);
  b.Cu            = b.Su + b.Nu * theRay;
  b.Cv            = b.Sv + b.Nv * theRay;
  b.V             = gp_Vec(b.Q, b.C);
  const double aT = b.T.Magnitude();
  b.TNorm         = aT < Eps ? 1. : aT;
  return b;
}

//! The equations of theBall: the middle of the contacts in the plane (thePlane, theD), the ball
//! through Q (|C - Q|^2 - R^2, of the scale the walk's tolerance of 2 Tol R reads), Q the point of
//! the edge nearest C ((C - Q) . T / |T|).
void EquationsOf(const BallAt& theBall,
                 const gp_Vec& thePlane,
                 const double  theD,
                 const double  theRay,
                 math_Vector&  F)
{
  F(1) = thePlane.XYZ().Dot(0.5 * (theBall.P.XYZ() + theBall.Q.XYZ())) + theD;
  F(2) = theBall.V.SquareMagnitude() - theRay * theRay;
  F(3) = theBall.V.Dot(theBall.T) / theBall.TNorm;
}

//! The derivatives of the equations of theBall in u, v, w.
void JacobianOf(const BallAt& theBall, const gp_Vec& thePlane, math_Matrix& D)
{
  D(1, 1)          = 0.5 * thePlane.Dot(theBall.Su);
  D(1, 2)          = 0.5 * thePlane.Dot(theBall.Sv);
  D(1, 3)          = 0.5 * thePlane.Dot(theBall.T);
  D(2, 1)          = 2. * theBall.V.Dot(theBall.Cu);
  D(2, 2)          = 2. * theBall.V.Dot(theBall.Cv);
  D(2, 3)          = -2. * theBall.V.Dot(theBall.T);
  const gp_Vec aTu = theBall.T / theBall.TNorm;
  D(3, 1)          = theBall.Cu.Dot(aTu);
  D(3, 2)          = theBall.Cv.Dot(aTu);
  D(3, 3) = -theBall.TNorm + theBall.V.Dot(theBall.K - aTu * aTu.Dot(theBall.K)) / theBall.TNorm;
}
} // namespace

//=================================================================================================

BRepBlend_SurfRstConstRad::BRepBlend_SurfRstConstRad(const occ::handle<Adaptor3d_Surface>& Surf,
                                                     const occ::handle<Adaptor3d_Surface>& SurfRst,
                                                     const occ::handle<Adaptor2d_Curve2d>& Rst,
                                                     const occ::handle<Adaptor3d_Curve>&   CGuide)
    : surf(Surf),
      surfrst(SurfRst),
      rst(Rst),
      cons(Rst, SurfRst),
      guide(CGuide),
      tguide(CGuide),
      prmrst(0.0),
      istangent(true),
      ray(0.0),
      choix(0),
      normtg(0.0),
      theD(0.),
      maxang(RealFirst()),
      minang(RealLast()),
      distmin(RealLast()),
      mySShape(BlendFunc_Rational)
{
}

//=================================================================================================

int BRepBlend_SurfRstConstRad::NbVariables() const
{
  return 3;
}

//=================================================================================================

int BRepBlend_SurfRstConstRad::NbEquations() const
{
  return 3;
}

//=================================================================================================

bool BRepBlend_SurfRstConstRad::Value(const math_Vector& X, math_Vector& F)
{
  const BallAt aBall = BallOf(surf, cons, X, ray);
  pts                = aBall.P;
  ptrst              = aBall.Q;
  EquationsOf(aBall, nplan, theD, ray, F);
  return true;
}

//=================================================================================================

bool BRepBlend_SurfRstConstRad::Derivatives(const math_Vector& X, math_Matrix& D)
{
  const BallAt aBall = BallOf(surf, cons, X, ray);
  pts                = aBall.P;
  ptrst              = aBall.Q;
  JacobianOf(aBall, nplan, D);
  return true;
}

//=================================================================================================

bool BRepBlend_SurfRstConstRad::Values(const math_Vector& X, math_Vector& F, math_Matrix& D)
{
  const BallAt aBall = BallOf(surf, cons, X, ray);
  pts                = aBall.P;
  ptrst              = aBall.Q;
  EquationsOf(aBall, nplan, theD, ray, F);
  JacobianOf(aBall, nplan, D);
  return true;
}

//=================================================================================================

void BRepBlend_SurfRstConstRad::Set(const occ::handle<Adaptor3d_Surface>& SurfRef,
                                    const occ::handle<Adaptor2d_Curve2d>& RstRef)
{
  surfref = SurfRef;
  rstref  = RstRef;
}

//=================================================================================================

void BRepBlend_SurfRstConstRad::Set(const double Param)
{
  d1gui = gp_Vec(0., 0., 0.);
  nplan = gp_Vec(0., 0., 0.);
  tguide->D2(Param, ptgui, d1gui, d2gui);
  normtg = d1gui.Magnitude();
  nplan.SetXYZ(d1gui.Normalized().XYZ());
  gp_XYZ nplanXYZ(nplan.XYZ());
  gp_XYZ ptguiXYZ(ptgui.XYZ());
  theD = nplanXYZ.Dot(ptguiXYZ);
  theD = theD * (-1.);
}

//=================================================================================================

void BRepBlend_SurfRstConstRad::Set(const double First, const double Last)
{
  tguide = guide->Trim(First, Last, 1.e-12);
}

//=================================================================================================

void BRepBlend_SurfRstConstRad::GetTolerance(math_Vector& Tolerance, const double Tol) const
{
  Tolerance(1) = surf->UResolution(Tol);
  Tolerance(2) = surf->VResolution(Tol);
  Tolerance(3) = cons.Resolution(Tol);
}

//=================================================================================================

void BRepBlend_SurfRstConstRad::GetBounds(math_Vector& InfBound, math_Vector& SupBound) const
{
  InfBound(1) = surf->FirstUParameter();
  InfBound(2) = surf->FirstVParameter();
  InfBound(3) = cons.FirstParameter();
  SupBound(1) = surf->LastUParameter();
  SupBound(2) = surf->LastVParameter();
  SupBound(3) = cons.LastParameter();

  if (!Precision::IsInfinite(InfBound(1)) && !Precision::IsInfinite(SupBound(1)))
  {
    double range = (SupBound(1) - InfBound(1));
    InfBound(1) -= range;
    SupBound(1) += range;
  }
  if (!Precision::IsInfinite(InfBound(2)) && !Precision::IsInfinite(SupBound(2)))
  {
    double range = (SupBound(2) - InfBound(2));
    InfBound(2) -= range;
    SupBound(2) += range;
  }
}

//=================================================================================================

bool BRepBlend_SurfRstConstRad::IsSolution(const math_Vector& Sol, const double Tol)
{
  math_Vector valsol(1, 3), secmember(1, 3);
  math_Matrix gradsol(1, 3, 1, 3);

  const BallAt aBall = BallOf(surf, cons, Sol, ray);
  EquationsOf(aBall, nplan, theD, ray, valsol);
  JacobianOf(aBall, nplan, gradsol);
  pts   = aBall.P;
  ptrst = aBall.Q;
  if (!(std::abs(valsol(1)) <= Tol && std::abs(valsol(2)) <= 2 * Tol * std::abs(ray)
        && std::abs(valsol(3)) <= Tol))
  {
    istangent = true;
    return false;
  }

  // Calculation of tangents: only the plane of the middle moves along the guide
  pt2ds   = gp_Pnt2d(Sol(1), Sol(2));
  prmrst  = Sol(3);
  pt2drst = rst->Value(prmrst);
  gp_Vec dnplan;
  dnplan.SetLinearForm(1. / normtg, d2gui, -1. / normtg * (nplan.Dot(d2gui)), nplan);
  const gp_Vec aMid(0.5 * (pts.XYZ() + ptrst.XYZ()) - ptgui.XYZ());
  secmember(1) = normtg - dnplan.Dot(aMid);
  secmember(2) = 0.;
  secmember(3) = 0.;

  math_Gauss Resol(gradsol);
  if (Resol.IsDone())
  {
    Resol.Solve(secmember);
    istangent = false;
  }
  else
  {
    math_SVD SingRS(gradsol);
    if (SingRS.IsDone())
    {
      math_Vector DEDT(1, 3);
      DEDT = secmember;
      SingRS.Solve(DEDT, secmember, 1.e-6);
      istangent = false;
    }
    else
    {
      istangent = true;
    }
  }
  // a section pinched to a point - the ball touching the face and the edge where the edge touches
  // the face, a rounding running out along an edge - has no tangent of its own: the walk steps on
  // without one
  if (pts.Distance(ptrst) < PINCHED_SHARE * std::abs(ray))
  {
    istangent = true;
  }
  // a section at its fold - the ball touching the face of the edge at its point on the edge - has
  // no tangent of its own either
  if (myFold == Fold::WithoutTangent && !istangent && aBall.V.SquareMagnitude() > gp::Resolution())
  {
    gp_Pnt aOnRst;
    gp_Vec aDu, aDv;
    surfrst->D1(pt2drst.X(), pt2drst.Y(), aOnRst, aDu, aDv);
    const gp_Vec aNormal = aDu.Crossed(aDv);
    if (aNormal.SquareMagnitude() > gp::Resolution()
        && aBall.V.Normalized().Crossed(aNormal.Normalized()).Magnitude() < FOLD)
    {
      istangent = true;
    }
  }

  if (!istangent)
  {
    tgs.SetLinearForm(secmember(1), aBall.Su, secmember(2), aBall.Sv);
    tgrst = secmember(3) * aBall.T;
    tg2ds.SetCoord(secmember(1), secmember(2));
    gp_Pnt bid;
    gp_Vec d1urst, d1vrst;
    surfrst->D1(pt2drst.X(), pt2drst.Y(), bid, d1urst, d1vrst);
    double a, b;
    t3dto2d(a, b, tgrst, d1urst, d1vrst);
    tg2drst.SetCoord(a, b);
  }

  // update of maxang: the radii from the centre to the contacts
  const gp_Vec ns   = gp_Vec(aBall.C, pts).Normalized();
  const gp_Vec ns2  = gp_Vec(aBall.C, ptrst).Normalized();
  const double Cosa = ns.Dot(ns2);
  double       Sina = nplan.Dot(ns.Crossed(ns2));
  if (choix % 2 != 0)
  {
    Sina = -Sina; // nplan is changed to -nplan
  }
  double Angle = std::acos(std::min(1., std::max(-1., Cosa)));
  if (Sina < 0.)
  {
    Angle = 2. * M_PI - Angle;
  }
  maxang  = std::max(maxang, Angle);
  minang  = std::min(minang, Angle);
  distmin = std::min(distmin, pts.Distance(ptrst));
  return true;
}

//=================================================================================================

double BRepBlend_SurfRstConstRad::GetMinimalDistance() const
{
  return distmin;
}

//=================================================================================================

const gp_Pnt& BRepBlend_SurfRstConstRad::PointOnS() const
{
  return pts;
}

//=================================================================================================

const gp_Pnt& BRepBlend_SurfRstConstRad::PointOnRst() const
{
  return ptrst;
}

//=================================================================================================

const gp_Pnt2d& BRepBlend_SurfRstConstRad::Pnt2dOnS() const
{
  return pt2ds;
}

//=================================================================================================

const gp_Pnt2d& BRepBlend_SurfRstConstRad::Pnt2dOnRst() const
{
  return pt2drst;
}

//=================================================================================================

double BRepBlend_SurfRstConstRad::ParameterOnRst() const
{
  return prmrst;
}

//=================================================================================================

bool BRepBlend_SurfRstConstRad::IsTangencyPoint() const
{
  return istangent;
}

//=================================================================================================

const gp_Vec& BRepBlend_SurfRstConstRad::TangentOnS() const
{
  if (istangent)
  {
    throw Standard_DomainError();
  }
  return tgs;
}

//=================================================================================================

const gp_Vec2d& BRepBlend_SurfRstConstRad::Tangent2dOnS() const
{
  if (istangent)
  {
    throw Standard_DomainError();
  }
  return tg2ds;
}

//=================================================================================================

const gp_Vec& BRepBlend_SurfRstConstRad::TangentOnRst() const
{
  if (istangent)
  {
    throw Standard_DomainError();
  }
  return tgrst;
}

//=================================================================================================

const gp_Vec2d& BRepBlend_SurfRstConstRad::Tangent2dOnRst() const
{
  if (istangent)
  {
    throw Standard_DomainError();
  }
  return tg2drst;
}

//=================================================================================================

bool BRepBlend_SurfRstConstRad::Decroch(const math_Vector& Sol, gp_Vec& NS, gp_Vec& TgS) const
{
  // the ball leaves the edge where it touches the face beyond it: the normal of that face at Q, in
  // the plane of the circle, turned from the centre, no longer stands against the way the circle
  // goes on at Q
  const BallAt aBall  = BallOf(surf, cons, Sol, ray);
  NS                  = aBall.Su.Crossed(aBall.Sv);
  const gp_Vec aGuide = choix % 2 == 1 ? -nplan : nplan;
  const gp_Vec aToP(aBall.C, aBall.P), aToQ(aBall.C, aBall.Q);
  const gp_Vec aPlane =
    CirclePlaneOf(aToP.Normalized(), aToQ.Normalized(), nullptr, nullptr, {aGuide, {}, {}}).N;
  TgS = aPlane.Crossed(aToP);

  double u, v;
  rstref->Value(Sol(3)).Coord(u, v);
  gp_Pnt bid;
  gp_Vec d1u, d1v;
  surfref->D1(u, v, bid, d1u, d1v);
  gp_Vec NRst = d1u.Crossed(d1v);
  NRst -= aPlane * aPlane.Dot(NRst);
  if (aToQ.Dot(NRst) < 0.)
  {
    NRst.Reverse();
  }
  const gp_Vec TgRst = aPlane.Crossed(aToQ);
  const double NT    = NRst.Magnitude() * TgRst.Magnitude();
  if (std::abs(NT) < 1.e-7)
  {
    return false; // Singularity or Incoherence.
  }
  return NRst.Dot(TgRst) / NT < 1.e-10;
}

//=================================================================================================

void BRepBlend_SurfRstConstRad::Set(const double Radius, const int Choix)
{
  choix = Choix;
  switch (choix)
  {
    case 1:
    case 2:
      ray = -std::abs(Radius);
      break;
    case 3:
    case 4:
      ray = std::abs(Radius);
      break;
    default:
      ray = -std::abs(Radius);
      break;
  }
}

//=================================================================================================

void BRepBlend_SurfRstConstRad::Set(const BlendFunc_SectionShape TypeSection)
{
  mySShape = TypeSection;
}

//=================================================================================================

void BRepBlend_SurfRstConstRad::Set(const BlendFunc_SectionFamily& Family)
{
  mySFamily = Family;
}

//=================================================================================================

void BRepBlend_SurfRstConstRad::Section(const double Param,
                                        const double U,
                                        const double V,
                                        const double W,
                                        double&      Pdeb,
                                        double&      Pfin,
                                        gp_Circ&     C)
{
  tguide->D1(Param, ptgui, d1gui);
  gp_Vec      aGuide = d1gui.Normalized();
  math_Vector X(1, 3);
  X(1)               = U;
  X(2)               = V;
  X(3)               = W;
  const BallAt aBall = BallOf(surf, cons, X, ray);
  pts                = aBall.P;
  ptrst              = aBall.Q;
  if (choix % 2 != 0)
  {
    aGuide.Reverse();
  }
  const gp_Vec ns = gp_Vec(aBall.C, pts).Normalized();
  gp_Vec       np =
    CirclePlaneOf(ns, gp_Vec(aBall.C, ptrst).Normalized(), nullptr, nullptr, {aGuide, {}, {}}).N;
  C.SetRadius(std::abs(ray));
  C.SetPosition(gp_Ax2(aBall.C, np, ns));
  Pdeb = 0;
  Pfin = ElCLib::Parameter(C, ptrst);

  // Test negative and almost null angles : Special case
  if (Pfin > 1.5 * M_PI)
  {
    np.Reverse();
    C.SetPosition(gp_Ax2(aBall.C, np, ns));
    Pfin = ElCLib::Parameter(C, ptrst);
  }
  if (Pfin < Precision::PConfusion())
  {
    Pfin += Precision::PConfusion();
  }
}

//=================================================================================================

bool BRepBlend_SurfRstConstRad::IsRational() const
{
  if (!mySFamily.IsCircle())
    return true;
  return (mySShape == BlendFunc_Rational || mySShape == BlendFunc_QuasiAngular);
}

//=================================================================================================

double BRepBlend_SurfRstConstRad::GetSectionSize() const
{
  return maxang * std::abs(ray);
}

//=================================================================================================

void BRepBlend_SurfRstConstRad::GetMinimalWeight(NCollection_Array1<double>& Weights) const
{
  if (!mySFamily.IsCircle())
  {
    BlendFunc::FamilyMinimalWeights(mySFamily, maxang, Weights);
    return;
  }
  BlendFunc::GetMinimalWeights(mySShape, myTConv, minang, maxang, Weights);
  // It is supposed that it does not depend on the Radius!
}

//=================================================================================================

int BRepBlend_SurfRstConstRad::NbIntervals(const GeomAbs_Shape S) const
{
  return guide->NbIntervals(BlendFunc::NextShape(S));
}

//=================================================================================================

void BRepBlend_SurfRstConstRad::Intervals(NCollection_Array1<double>& T,
                                          const GeomAbs_Shape         S) const
{
  guide->Intervals(T, BlendFunc::NextShape(S));
}

//=================================================================================================

void BRepBlend_SurfRstConstRad::GetShape(int& NbPoles, int& NbKnots, int& Degree, int& NbPoles2d)
{
  NbPoles2d = 2;
  if (!mySFamily.IsCircle())
  {
    BlendFunc::FamilyShape(mySFamily, NbPoles, NbKnots, Degree, myTConv);
    return;
  }
  BlendFunc::GetShape(mySShape, maxang, NbPoles, NbKnots, Degree, myTConv);
}

//=======================================================================
// function : GetTolerance
// purpose  : Find Tolerance to be used in approximations.
//=======================================================================

void BRepBlend_SurfRstConstRad::GetTolerance(const double BoundTol,
                                             const double SurfTol,
                                             const double AngleTol,
                                             math_Vector& Tol3d,
                                             math_Vector& Tol1d) const
{
  int    low = Tol3d.Lower(), up = Tol3d.Upper();
  double Tol;
  Tol = GeomFill::GetTolerance(myTConv, minang, std::abs(ray), AngleTol, SurfTol);
  Tol1d.Init(SurfTol);
  Tol3d.Init(SurfTol);
  // the second pole of a curvature-continuous section stands a share Leg of the way to the meeting
  // of the tangents (as `BlendFunc_ConstRad::GetTolerance`)
  const double lever = mySFamily.Kind == BlendFunc_CurvatureContinuousSection ? mySFamily.Leg : 1.0;
  Tol3d(low + 1) = Tol3d(up - 1) = std::min(lever * Tol, SurfTol);
  Tol3d(low) = Tol3d(up) = std::min(Tol, BoundTol);
}

//=================================================================================================

void BRepBlend_SurfRstConstRad::Knots(NCollection_Array1<double>& TKnots)
{
  GeomFill::Knots(myTConv, TKnots);
}

//=================================================================================================

void BRepBlend_SurfRstConstRad::Mults(NCollection_Array1<int>& TMults)
{
  if (!mySFamily.IsCircle())
  {
    BlendFunc::FamilyMults(mySFamily, TMults);
    return;
  }
  GeomFill::Mults(myTConv, TMults);
}

//=================================================================================================

void BRepBlend_SurfRstConstRad::Section(const Blend_Point&            P,
                                        NCollection_Array1<gp_Pnt>&   Poles,
                                        NCollection_Array1<gp_Pnt2d>& Poles2d,
                                        NCollection_Array1<double>&   Weights)
{
  double       u1, v1;
  const double prm = P.Parameter();
  const int    low = Poles.Lower();
  const int    upp = Poles.Upper();

  tguide->D1(prm, ptgui, d1gui);
  nplan = d1gui.Normalized();

  P.ParametersOnS(u1, v1);
  const double   w    = P.ParameterOnC(); // jlr : point on curve not on surface
  const gp_Pnt2d pt2d = rst->Value(w);
  math_Vector    X(1, 3);
  X(1)               = u1;
  X(2)               = v1;
  X(3)               = w;
  const BallAt aBall = BallOf(surf, cons, X, ray);
  pts                = aBall.P;
  ptrst              = aBall.Q;
  distmin            = std::min(distmin, pts.Distance(ptrst));

  Poles2d(Poles2d.Lower()).SetCoord(u1, v1);
  Poles2d(Poles2d.Upper()).SetCoord(pt2d.X(), pt2d.Y());

  // Linear Case
  if (mySShape == BlendFunc_Linear)
  {
    Poles(low)   = pts;
    Poles(upp)   = ptrst;
    Weights(low) = 1.0;
    Weights(upp) = 1.0;
    return;
  }
  if (!mySFamily.IsCircle())
  {
    BlendFunc::RestrictedSectionAt(mySFamily, myTConv, StateAt(prm, u1, v1, w), Poles, Weights);
    return;
  }
  const gp_Vec              aGuide = choix % 2 != 0 ? -nplan : nplan;
  const gp_Vec              ns     = gp_Vec(aBall.C, pts).Normalized();
  const gp_Vec              ns2    = gp_Vec(aBall.C, ptrst).Normalized();
  const gp_Vec              np     = CirclePlaneOf(ns, ns2, nullptr, nullptr, {aGuide, {}, {}}).N;
  BlendFunc_SectionContacts contacts0;
  contacts0.First = {surf.get(), u1, v1, 0.0, 0.0, 0.0, 0.0};
  BlendFunc::SectionOf(mySFamily,
                       myTConv,
                       ns,
                       ns2,
                       np,
                       pts,
                       ptrst,
                       std::abs(ray),
                       aBall.C,
                       Poles,
                       Weights,
                       &contacts0);
}

//=================================================================================================

BlendFunc_RestrictedState BRepBlend_SurfRstConstRad::StateAt(const double Prm,
                                                   const double U1,
                                                   const double V1,
                                                   const double W) const
{
  BlendFunc_RestrictedState state;
  gp_Pnt                    guidePnt;
  gp_Vec                    aGuide;
  tguide->D1(Prm, guidePnt, aGuide);
  // the plane the section is laid in is the plane of the radii of the ball, given as the spine the
  // family is laid across (turned back as Turned turns it): the true normal lies in that plane, so
  // its projection there keeps it
  math_Vector X(1, 3);
  X(1)               = U1;
  X(2)               = V1;
  X(3)               = W;
  const BallAt aBall = BallOf(surf, cons, X, ray);
  aGuide.Normalize();
  const bool   isTurned = choix % 2 != 0;
  const gp_Vec aPlane   = CirclePlaneOf(gp_Vec(aBall.C, aBall.P).Normalized(),
                                        gp_Vec(aBall.C, aBall.Q).Normalized(),
                                        nullptr,
                                        nullptr,
                                        {isTurned ? -aGuide : aGuide, {}, {}})
                            .N;
  state.Spine           = isTurned ? -aPlane : aPlane;
  state.Surface = surf.get();
  state.U       = U1;
  state.V       = V1;
  state.OnEdge  = cons.Value(W);
  state.Radius  = ray;
  state.Turned  = choix % 2 != 0;
  if (!surfref.IsNull() && !rstref.IsNull())
  {
    state.Reference = surfref.get();
    rstref->Value(W).Coord(state.RefU, state.RefV);
  }
  return state;
}

//=================================================================================================

bool BRepBlend_SurfRstConstRad::Section(const Blend_Point&            P,
                                        NCollection_Array1<gp_Pnt>&   Poles,
                                        NCollection_Array1<gp_Vec>&   DPoles,
                                        NCollection_Array1<gp_Pnt2d>& Poles2d,
                                        NCollection_Array1<gp_Vec2d>& DPoles2d,
                                        NCollection_Array1<double>&   Weights,
                                        NCollection_Array1<double>&   DWeights)
{
  math_Vector sol(1, 3), secmember(1, 3);
  math_Matrix gradsol(1, 3, 1, 3);

  const double prm = P.Parameter();
  const int    low = Poles.Lower();
  const int    upp = Poles.Upper();
  bool         istgt;

  tguide->D2(prm, ptgui, d1gui, d2gui);
  normtg = d1gui.Magnitude();
  nplan  = d1gui.Normalized();
  gp_Vec dnplan;
  dnplan.SetLinearForm(1. / normtg, d2gui, -1. / normtg * (nplan.Dot(d2gui)), nplan);

  P.ParametersOnS(sol(1), sol(2));
  sol(3) = prmrst = P.ParameterOnC();
  pt2drst         = rst->Value(prmrst);

  const BallAt aBall = BallOf(surf, cons, sol, ray);
  JacobianOf(aBall, nplan, gradsol);
  pts   = aBall.P;
  ptrst = aBall.Q;

  // only the plane of the middle moves along the guide: the normals do not depend on it
  const gp_Vec aMid(0.5 * (pts.XYZ() + ptrst.XYZ()) - ptgui.XYZ());
  secmember(1) = normtg - dnplan.Dot(aMid);
  secmember(2) = 0.;
  secmember(3) = 0.;

  math_Gauss Resol(gradsol, 1.e-9);
  if (Resol.IsDone())
  {
    istgt = false;
    Resol.Solve(secmember);
  }
  else
  {
    math_SVD SingRS(gradsol);
    if (SingRS.IsDone())
    {
      math_Vector DEDT(1, 3);
      DEDT = secmember;
      SingRS.Solve(DEDT, secmember, 1.e-6);
      istgt = false;
    }
    else
    {
      istgt = true;
    }
  }

  // the radii from the centre to the contacts and, along the walk, their derivatives
  const double aRadius = std::abs(ray);
  const gp_Vec ns      = gp_Vec(aBall.C, pts) / aRadius;
  const gp_Vec aToQ(aBall.C, ptrst);
  const double aToQNorm = aToQ.Magnitude();
  const gp_Vec ns2      = aToQ / aToQNorm;
  gp_Vec       dnw, dn2w, tgct;
  if (!istgt)
  {
    tgs.SetLinearForm(secmember(1), aBall.Su, secmember(2), aBall.Sv);
    tgrst                 = secmember(3) * aBall.T;
    const gp_Vec aDNormal = secmember(1) * aBall.Nu + secmember(2) * aBall.Nv;
    tgct                  = tgs + ray * aDNormal;
    dnw                   = aDNormal * (-ray / aRadius);
    const gp_Vec aDToQ    = tgrst - tgct;
    dn2w                  = (aDToQ - ns2 * ns2.Dot(aDToQ)) / aToQNorm;
  }

  // Tops 2D
  Poles2d(Poles2d.Lower()).SetCoord(sol(1), sol(2));
  Poles2d(Poles2d.Upper()).SetCoord(pt2drst.X(), pt2drst.Y());
  if (!istgt)
  {
    DPoles2d(Poles2d.Lower()).SetCoord(secmember(1), secmember(2));
    gp_Pnt bid;
    gp_Vec d1urst, d1vrst;
    surfrst->D1(pt2drst.X(), pt2drst.Y(), bid, d1urst, d1vrst);
    double a, b;
    t3dto2d(a, b, tgrst, d1urst, d1vrst);
    DPoles2d(Poles2d.Upper()).SetCoord(a, b);
  }

  // Linear Case
  if (mySShape == BlendFunc_Linear)
  {
    Poles(low)   = pts;
    Poles(upp)   = ptrst;
    Weights(low) = 1.0;
    Weights(upp) = 1.0;
    if (!istgt)
    {
      DPoles(low)   = tgs;
      DPoles(upp)   = tgrst;
      DWeights(low) = 0.0;
      DWeights(upp) = 0.0;
    }
    return (!istgt);
  }

  // Case of the circle: in the plane of its radii, turned with the guide as the sides turn it
  const gp_Vec      aGuide  = choix % 2 != 0 ? -nplan : nplan;
  const gp_Vec      aDGuide = choix % 2 != 0 ? -dnplan : dnplan;
  const gp_Vec      aD[2]   = {dnw, dn2w};
  const CirclePlane aPlane =
    CirclePlaneOf(ns, ns2, istgt ? nullptr : aD, nullptr, {aGuide, aDGuide, {}});
  if (!istgt && !mySFamily.IsCircle())
  {
    // a family cut at the edge: its derivatives read from the states either side, along the tangent of the state
    const double h = BlendFunc::RestrictedStep;
    BlendFunc::RestrictedSectionD1(mySFamily,
                                   myTConv,
                                   StateAt(prm, sol(1), sol(2), sol(3)),
                                   StateAt(prm + h, sol(1) + h * secmember(1), sol(2) + h * secmember(2), sol(3) + h * secmember(3)),
                                   StateAt(prm - h, sol(1) - h * secmember(1), sol(2) - h * secmember(2), sol(3) - h * secmember(3)),
                                   h,
                                   Poles,
                                   DPoles,
                                   Weights,
                                   DWeights);
    return true;
  }
  // at a point of tangency the derivatives are none; the section is the one D0 lays
  if (istgt && !mySFamily.IsCircle())
  {
    BlendFunc::RestrictedSectionAt(mySFamily, myTConv, StateAt(prm, sol(1), sol(2), sol(3)), Poles, Weights);
    return false;
  }
  if (!istgt)
  {
    BlendFunc_SectionContacts contacts;
    contacts.First = {surf.get(), sol(1), sol(2), secmember(1), secmember(2), 0.0, 0.0};
    return BlendFunc::SectionOf(mySFamily,
                                myTConv,
                                ns,
                                ns2,
                                dnw,
                                dn2w,
                                aPlane.N,
                                aPlane.DN,
                                pts,
                                ptrst,
                                tgs,
                                tgrst,
                                aRadius,
                                0,
                                aBall.C,
                                tgct,
                                Poles,
                                DPoles,
                                Weights,
                                DWeights,
                                &contacts);
  }
  BlendFunc_SectionContacts contacts0;
  contacts0.First = {surf.get(), sol(1), sol(2), 0.0, 0.0, 0.0, 0.0};
  BlendFunc::SectionOf(mySFamily,
                       myTConv,
                       ns,
                       ns2,
                       aPlane.N,
                       pts,
                       ptrst,
                       aRadius,
                       aBall.C,
                       Poles,
                       Weights,
                       &contacts0);
  return false;
}

//=================================================================================================

bool BRepBlend_SurfRstConstRad::Section(const Blend_Point&,
                                        NCollection_Array1<gp_Pnt>&,
                                        NCollection_Array1<gp_Vec>&,
                                        NCollection_Array1<gp_Vec>&,
                                        NCollection_Array1<gp_Pnt2d>&,
                                        NCollection_Array1<gp_Vec2d>&,
                                        NCollection_Array1<gp_Vec2d>&,
                                        NCollection_Array1<double>&,
                                        NCollection_Array1<double>&,
                                        NCollection_Array1<double>&)
{
  return false;
}

void BRepBlend_SurfRstConstRad::Resolution(const int    IC2d,
                                           const double Tol,
                                           double&      TolU,
                                           double&      TolV) const
{
  if (IC2d == 1)
  {
    TolU = surf->UResolution(Tol);
    TolV = surf->VResolution(Tol);
  }
  else
  {
    TolU = surfrst->UResolution(Tol);
    TolV = surfrst->VResolution(Tol);
  }
}
