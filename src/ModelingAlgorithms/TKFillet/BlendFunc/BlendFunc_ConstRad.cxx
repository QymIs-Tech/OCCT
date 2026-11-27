// Created on: 1993-12-02
// Created by: Jacques GOUSSARD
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

// Modified 09/09/1996 PMN Adde Nb(Intervalls), IsRationnal
//                         Optimisation, use of GetCircle
// Modified 20/02/1998 PMN Singular surfaces management

#include <Adaptor3d_Curve.hxx>
#include <Blend_Point.hxx>
#include <BlendFunc.hxx>
#include <BlendFunc_ConstRad.hxx>
#include <BlendFunc_NormalJet.hxx>
#include <ElCLib.hxx>
#include <GeomFill.hxx>
#include <gp.hxx>
#include <gp_Ax1.hxx>
#include <gp_Circ.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>
#include <math_Gauss.hxx>
#include <math_Matrix.hxx>
#include <math_SVD.hxx>
#include <Precision.hxx>
#include <Standard_DomainError.hxx>
#include <Standard_NotImplemented.hxx>
#include <Standard_TypeDef.hxx>

#define Eps 1.e-15

namespace
{
using BlendFunc_NormalJet::NormalJet;
using BlendFunc_NormalJet::UnitNormalOf;

//! Rows 2 to 4 of column theCol of theD set to theV.
void SetColumn(math_Matrix& theD, const int theCol, const gp_Vec& theV)
{
  theD(2, theCol) = theV.X();
  theD(3, theCol) = theV.Y();
  theD(4, theCol) = theV.Z();
}

//! Rows 2 to 4 of theD at (theI, theJ) and (theJ, theI) set to theV.
void SetCell(BlendFunc_Tensor& theD, const int theI, const int theJ, const gp_Vec& theV)
{
  theD(2, theI, theJ) = theD(2, theJ, theI) = theV.X();
  theD(3, theI, theJ) = theD(3, theJ, theI) = theV.Y();
  theD(4, theI, theJ) = theD(4, theJ, theI) = theV.Z();
}

//! The plane of the circle of the ball through the contacts, from the directions theTo1 and theTo2
//! from its centre to them: their cross product made unit and turned to the side of theFallback.N
//! (the plane of the guide oriented as the choice of sides orients it, so that an arc turning past
//! pi is still the arc from the first contact to the second about it), with its derivatives in the
//! parameter of the walk from theD (the first derivatives of theTo1 and theTo2) and theDD (the
//! second; each array of two, or null); theFallback where the two directions are parallel.
struct CirclePlane
{
  gp_Vec N, DN, D2N;
};

CirclePlane CirclePlaneOf(const gp_Vec&      theTo1,
                          const gp_Vec&      theTo2,
                          const gp_Vec*      theD,
                          const gp_Vec*      theDD,
                          const CirclePlane& theFallback)
{
  const gp_Vec aM = theTo1.Crossed(theTo2);
  const double aR = aM.Magnitude();
  // parallel within 1e-9: an end of tangent faces, where the walk takes the plane of the guide
  if (aR < 1.e-9)
  {
    return theFallback;
  }
  // turned with the plane of the guide: the cross product points the other way past pi
  const double aSign = aM.Dot(theFallback.N) < 0. ? -1. : 1.;
  CirclePlane  aP;
  aP.N = aM * (aSign / aR);
  if (theD == nullptr)
  {
    return aP;
  }
  const gp_Vec aDM = (theD[0].Crossed(theTo2) + theTo1.Crossed(theD[1])) * aSign;
  const double aDR = aP.N.Dot(aDM);
  aP.DN            = (aDM - aP.N * aDR) / aR;
  if (theDD == nullptr)
  {
    return aP;
  }
  const gp_Vec aD2M =
    (theDD[0].Crossed(theTo2) + 2. * theD[0].Crossed(theD[1]) + theTo1.Crossed(theDD[1])) * aSign;
  const double aD2R = aP.DN.Dot(aDM) + aP.N.Dot(aD2M);
  aP.D2N            = (aD2M - aP.DN * aDR * 2. - aP.N * aD2R) / aR;
  return aP;
}
} // namespace

//=================================================================================================

BlendFunc_ConstRad::BlendFunc_ConstRad(const occ::handle<Adaptor3d_Surface>& S1,
                                       const occ::handle<Adaptor3d_Surface>& S2,
                                       const occ::handle<Adaptor3d_Curve>&   C)
    : surf1(S1),
      surf2(S2),
      curv(C),
      tcurv(C),
      istangent(true),
      param(0.0),
      ray1(0.0),
      ray2(0.0),
      choix(0),
      xval(1, 4),
      E(1, 4),
      DEDX(1, 4, 1, 4),
      DEDT(1, 4),
      D2EDX2(4, 4, 4),
      D2EDXDT(1, 4, 1, 4),
      D2EDT2(1, 4),
      maxang(RealFirst()),
      minang(RealLast()),
      distmin(RealLast()),
      mySShape(BlendFunc_Rational)
{
  // Initialisation of cash control variables.
  tval = -9.876e100;
  xval.Init(-9.876e100);
  myXOrder = -1;
  myTOrder = -1;
  myTConv  = Convert_TgtThetaOver2;
}

//=================================================================================================

int BlendFunc_ConstRad::NbEquations() const
{
  return 4;
}

//=================================================================================================

void BlendFunc_ConstRad::Set(const double Radius, const int Choix)
{
  choix = Choix;
  switch (choix)
  {
    case 1:
    case 2: {
      ray1 = -Radius;
      ray2 = -Radius;
    }
    break;
    case 3:
    case 4: {
      ray1 = Radius;
      ray2 = -Radius;
    }
    break;
    case 5:
    case 6: {
      ray1 = Radius;
      ray2 = Radius;
    }
    break;
    case 7:
    case 8: {
      ray1 = -Radius;
      ray2 = Radius;
    }
    break;
    default:
      ray1 = ray2 = -Radius;
  }
}

//=================================================================================================

void BlendFunc_ConstRad::Set(const BlendFunc_SectionShape TypeSection)
{
  mySShape = TypeSection;
}

//=================================================================================================

void BlendFunc_ConstRad::Set(const BlendFunc_SectionFamily& Family)
{
  mySFamily = Family;
}

//=======================================================================
// function : ComputeValues
// purpose  : OBLIGATORY passage for all calculations
//           This method manages positioning on Surfaces and Curves
//           Calculate the equations and their partial derivates
//           Stock certain intermediate results in fields to
//           use in other methods.
//=======================================================================

bool BlendFunc_ConstRad::ComputeValues(const math_Vector& X,
                                       const int          Order,
                                       const bool         byParam,
                                       const double       Param)
{
  // Per-thread scratch, reused across calls via the t_OK / myX_OK guards below.
  static thread_local gp_Vec d3u1, d3v1, d3uuv1, d3uvv1, d3u2, d3v2, d3uuv2, d3uvv2;
  static thread_local gp_Vec d1gui, d2gui, d3gui;
  static thread_local gp_Pnt ptgui;
  static thread_local double invnormtg, dinvnormtg;
  double                     T = Param, aux;

  // Case of implicite parameter
  if (!byParam)
  {
    T = param;
  }

  // Is the work already done ?
  bool myX_OK = (Order <= myXOrder);
  for (int ii = 1; ((ii <= X.Length()) && myX_OK); ii++)
  {
    myX_OK = (X(ii) == xval(ii));
  }

  bool t_OK = ((T == tval) && ((Order <= myTOrder) || (!byParam)));

  if (myX_OK && (t_OK))
  {
    return true;
  }

  // Processing of t
  if (!t_OK)
  {
    tval = T;
    if (byParam)
    {
      myTOrder = Order;
    }
    else
    {
      myTOrder = 0;
    }
    //----- Positioning on the curve ----------------
    switch (myTOrder)
    {
      case 0: {
        tcurv->D1(T, ptgui, d1gui);
        nplan = d1gui.Normalized();
      }
      break;

      case 1: {
        tcurv->D2(T, ptgui, d1gui, d2gui);
        nplan     = d1gui.Normalized();
        invnormtg = ((double)1) / d1gui.Magnitude();
        dnplan.SetLinearForm(invnormtg, d2gui, -invnormtg * (nplan.Dot(d2gui)), nplan);
        break;
      }
      case 2: {
        tcurv->D3(T, ptgui, d1gui, d2gui, d3gui);
        nplan     = d1gui.Normalized();
        invnormtg = ((double)1) / d1gui.Magnitude();
        dnplan.SetLinearForm(invnormtg, d2gui, -invnormtg * (nplan.Dot(d2gui)), nplan);
        dinvnormtg = -nplan.Dot(d2gui) * invnormtg * invnormtg;
        d2nplan.SetLinearForm(invnormtg, d3gui, dinvnormtg, d2gui);
        aux = dinvnormtg * (nplan.Dot(d2gui)) + invnormtg * (dnplan.Dot(d2gui) + nplan.Dot(d3gui));
        d2nplan.SetLinearForm(-invnormtg * (nplan.Dot(d2gui)), dnplan, -aux, nplan, d2nplan);
        break;
      }
      default:
        return false;
    }
  }

  // Processing of X
  if (!myX_OK)
  {
    xval     = X;
    myXOrder = Order;
    //-------------- Positioning on surfaces -----------------
    switch (myXOrder)
    {
      case 0: {
        surf1->D1(X(1), X(2), pts1, d1u1, d1v1);
        nsurf1 = d1u1.Crossed(d1v1);
        surf2->D1(X(3), X(4), pts2, d1u2, d1v2);
        nsurf2 = d1u2.Crossed(d1v2);
        break;
      }
      case 1: {
        surf1->D2(X(1), X(2), pts1, d1u1, d1v1, d2u1, d2v1, d2uv1);
        nsurf1 = d1u1.Crossed(d1v1);
        dns1u1 = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
        dns1v1 = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));
        surf2->D2(X(3), X(4), pts2, d1u2, d1v2, d2u2, d2v2, d2uv2);
        nsurf2 = d1u2.Crossed(d1v2);
        dns1u2 = d2u2.Crossed(d1v2).Added(d1u2.Crossed(d2uv2));
        dns1v2 = d2uv2.Crossed(d1v2).Added(d1u2.Crossed(d2v2));
        break;
      }
      case 2: {
        surf1->D3(X(1), X(2), pts1, d1u1, d1v1, d2u1, d2v1, d2uv1, d3u1, d3v1, d3uuv1, d3uvv1);
        nsurf1 = d1u1.Crossed(d1v1);
        dns1u1 = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
        dns1v1 = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));

        surf2->D3(X(3), X(4), pts2, d1u2, d1v2, d2u2, d2v2, d2uv2, d3u2, d3v2, d3uuv2, d3uvv2);
        nsurf2 = d1u2.Crossed(d1v2);
        dns1u2 = d2u2.Crossed(d1v2).Added(d1u2.Crossed(d2uv2));
        dns1v2 = d2uv2.Crossed(d1v2).Added(d1u2.Crossed(d2v2));
        break;
      }
      default:
        return false;
    }
    // Case of degenerated surfaces
    if (nsurf1.Magnitude() < Eps)
    {
      // gp_Vec normal;
      gp_Pnt2d P(X(1), X(2));
      if (Order == 0)
      {
        BlendFunc::ComputeNormal(surf1, P, nsurf1);
      }
      else
      {
        BlendFunc::ComputeDNormal(surf1, P, nsurf1, dns1u1, dns1v1);
      }
    }
    if (nsurf2.Magnitude() < Eps)
    {
      // gp_Vec normal;
      gp_Pnt2d P(X(3), X(4));
      if (Order == 0)
      {
        BlendFunc::ComputeNormal(surf2, P, nsurf2);
      }
      else
      {
        BlendFunc::ComputeDNormal(surf2, P, nsurf2, dns1u2, dns1v2);
      }
    }
  }

  // -------------------- Positioning of order 0 ---------------------
  // E(1): the middle of the contacts in the plane normal to the guide; E(2..4): the ball of radius
  // R touching both surfaces, its centre P1 + R n1 = P2 + R n2 with the unit normals of the
  // surfaces at the contacts: a circle in that plane touching the traces of the surfaces in it cuts
  // into the faces where the normals lean along a curved guide, by up to 0.12 mm at R3
  const double theD = -(nplan.XYZ().Dot(ptgui.XYZ()));
  E(1)              = nplan.XYZ().Dot(pts1.XYZ() + pts2.XYZ()) / 2 + theD;

  const NormalJet aN1 = UnitNormalOf(nsurf1);
  const NormalJet aN2 = UnitNormalOf(nsurf2);
  gp_Vec          resul;
  resul.SetLinearForm(ray1, aN1.Normal, gp_Vec(pts2, pts1));
  resul.Subtract(ray2 * aN2.Normal);
  E(2) = resul.X();
  E(3) = resul.Y();
  E(4) = resul.Z();

  // -------------------- Positioning of order 1 ---------------------
  if (Order >= 1)
  {
    DEDX(1, 1) = nplan.Dot(d1u1) / 2;
    DEDX(1, 2) = nplan.Dot(d1v1) / 2;
    DEDX(1, 3) = nplan.Dot(d1u2) / 2;
    DEDX(1, 4) = nplan.Dot(d1v2) / 2;

    dndu1 = aN1.Along(dns1u1);
    dndv1 = aN1.Along(dns1v1);
    dndu2 = aN2.Along(dns1u2);
    dndv2 = aN2.Along(dns1v2);
    SetColumn(DEDX, 1, ray1 * dndu1 + d1u1);
    SetColumn(DEDX, 2, ray1 * dndv1 + d1v1);
    SetColumn(DEDX, 3, -ray2 * dndu2 - d1u2);
    SetColumn(DEDX, 4, -ray2 * dndv2 - d1v2);

    if (byParam)
    {
      // the normals do not depend on the guide
      dn1w.SetCoord(0., 0., 0.);
      dn2w.SetCoord(0., 0., 0.);
      const gp_Vec aMid((pts1.XYZ() + pts2.XYZ()) / 2 - ptgui.XYZ());
      DEDT(1) = dnplan.Dot(aMid) - 1. / invnormtg;
      DEDT(2) = DEDT(3) = DEDT(4) = 0.;
    }
    // ------   Positioning of order 2  -----------------------------
    if (Order == 2)
    {
      D2EDX2.Init(0);

      D2EDX2(1, 1, 1) = nplan.Dot(d2u1) / 2;
      D2EDX2(1, 2, 1) = D2EDX2(1, 1, 2) = nplan.Dot(d2uv1) / 2;
      D2EDX2(1, 2, 2)                   = nplan.Dot(d2v1) / 2;

      D2EDX2(1, 3, 3) = nplan.Dot(d2u2) / 2;
      D2EDX2(1, 4, 3) = D2EDX2(1, 3, 4) = nplan.Dot(d2uv2) / 2;
      D2EDX2(1, 4, 4)                   = nplan.Dot(d2v2) / 2;

      // the second derivatives of the cross products of the first ones
      const gp_Vec d2ns1u1  = d3u1.Crossed(d1v1) + 2. * d2u1.Crossed(d2uv1) + d1u1.Crossed(d3uuv1);
      const gp_Vec d2ns1uv1 = d3uuv1.Crossed(d1v1) + d2u1.Crossed(d2v1) + d1u1.Crossed(d3uvv1);
      const gp_Vec d2ns1v1  = d1u1.Crossed(d3v1) + 2. * d2uv1.Crossed(d2v1) + d3uvv1.Crossed(d1v1);
      const gp_Vec d2ns1u2  = d3u2.Crossed(d1v2) + 2. * d2u2.Crossed(d2uv2) + d1u2.Crossed(d3uuv2);
      const gp_Vec d2ns1uv2 = d3uuv2.Crossed(d1v2) + d2u2.Crossed(d2v2) + d1u2.Crossed(d3uvv2);
      const gp_Vec d2ns1v2  = d1u2.Crossed(d3v2) + 2. * d2uv2.Crossed(d2v2) + d3uvv2.Crossed(d1v2);

      d2ndu1  = aN1.Across(dns1u1, dns1u1, d2ns1u1);
      d2nduv1 = aN1.Across(dns1u1, dns1v1, d2ns1uv1);
      d2ndv1  = aN1.Across(dns1v1, dns1v1, d2ns1v1);
      d2ndu2  = aN2.Across(dns1u2, dns1u2, d2ns1u2);
      d2nduv2 = aN2.Across(dns1u2, dns1v2, d2ns1uv2);
      d2ndv2  = aN2.Across(dns1v2, dns1v2, d2ns1v2);

      SetCell(D2EDX2, 1, 1, ray1 * d2ndu1 + d2u1);
      SetCell(D2EDX2, 1, 2, ray1 * d2nduv1 + d2uv1);
      SetCell(D2EDX2, 2, 2, ray1 * d2ndv1 + d2v1);
      SetCell(D2EDX2, 3, 3, -ray2 * d2ndu2 - d2u2);
      SetCell(D2EDX2, 3, 4, -ray2 * d2nduv2 - d2uv2);
      SetCell(D2EDX2, 4, 4, -ray2 * d2ndv2 - d2v2);

      if (byParam)
      {
        //  ---------- Derivation double in t, X: only the plane of E(1) moves --------------
        D2EDXDT.Init(0);
        D2EDXDT(1, 1) = dnplan.Dot(d1u1) / 2;
        D2EDXDT(1, 2) = dnplan.Dot(d1v1) / 2;
        D2EDXDT(1, 3) = dnplan.Dot(d1u2) / 2;
        D2EDXDT(1, 4) = dnplan.Dot(d1v2) / 2;
        d2ndtu1.SetCoord(0., 0., 0.);
        d2ndtv1.SetCoord(0., 0., 0.);
        d2ndtu2.SetCoord(0., 0., 0.);
        d2ndtv2.SetCoord(0., 0., 0.);
        d2n1w.SetCoord(0., 0., 0.);
        d2n2w.SetCoord(0., 0., 0.);

        //  ---------- Derivation double in t -----------------------------
        const gp_Vec aMid((pts1.XYZ() + pts2.XYZ()) / 2 - ptgui.XYZ());
        D2EDT2(1) = d2nplan.Dot(aMid) - 2 * dnplan.Dot(d1gui) - nplan.Dot(d2gui);
        D2EDT2(2) = D2EDT2(3) = D2EDT2(4) = 0.;
      }
    }
  }
  return true;
}

//=================================================================================================

void BlendFunc_ConstRad::Set(const double Param)
{
  param = Param;
}

//=======================================================================
// function : Set
// purpose  : Segmentation of the useful part of the curve
//           Precision is taken at random and small !?
//=======================================================================

void BlendFunc_ConstRad::Set(const double First, const double Last)
{
  tcurv = curv->Trim(First, Last, 1.e-12);
}

//=================================================================================================

void BlendFunc_ConstRad::GetTolerance(math_Vector& Tolerance, const double Tol) const
{
  Tolerance(1) = surf1->UResolution(Tol);
  Tolerance(2) = surf1->VResolution(Tol);
  Tolerance(3) = surf2->UResolution(Tol);
  Tolerance(4) = surf2->VResolution(Tol);
}

//=================================================================================================

void BlendFunc_ConstRad::GetBounds(math_Vector& InfBound, math_Vector& SupBound) const
{
  InfBound(1) = surf1->FirstUParameter();
  InfBound(2) = surf1->FirstVParameter();
  InfBound(3) = surf2->FirstUParameter();
  InfBound(4) = surf2->FirstVParameter();
  SupBound(1) = surf1->LastUParameter();
  SupBound(2) = surf1->LastVParameter();
  SupBound(3) = surf2->LastUParameter();
  SupBound(4) = surf2->LastVParameter();

  for (int i = 1; i <= 4; i++)
  {
    if (!Precision::IsInfinite(InfBound(i)) && !Precision::IsInfinite(SupBound(i)))
    {
      double range = (SupBound(i) - InfBound(i));
      InfBound(i) -= range;
      SupBound(i) += range;
    }
  }
}

//=================================================================================================

bool BlendFunc_ConstRad::IsSolution(const math_Vector& Sol, const double Tol)
{
  double Cosa, Sina, Angle;
  bool   Ok = true;

  Ok = ComputeValues(Sol, 1, true, param);

  if (std::abs(E(1)) <= Tol && E(2) * E(2) + E(3) * E(3) + E(4) * E(4) <= Tol * Tol)
  {

    // ns1, ns2 and  np are copied locally to avoid crushing the fields !
    gp_Vec ns1, ns2, np;
    ns1 = nsurf1;
    ns2 = nsurf2;
    np  = nplan;

    ns1 = UnitNormalOf(ns1).Normal;
    ns2 = UnitNormalOf(ns2).Normal;

    double      maxpiv = 1.e-9;
    math_Vector controle(1, 4), solution(1, 4), tolerances(1, 4);
    GetTolerance(tolerances, Tol);

    istangent = true;
    math_Gauss Resol(DEDX, maxpiv);
    if (Resol.IsDone())
    {
      Resol.Solve(-DEDT, solution);
      istangent = false;
      controle  = DEDT.Added(DEDX.Multiplied(solution));
      if (std::abs(controle(1)) > tolerances(1) || std::abs(controle(2)) > tolerances(2)
          || std::abs(controle(3)) > tolerances(3) || std::abs(controle(4)) > tolerances(4))
      {
        istangent = true;
      }
    }

    if (istangent)
    {
      math_SVD SingRS(DEDX);
      if (SingRS.IsDone())
      {
        SingRS.Solve(-DEDT, solution, 1.e-6);
        istangent = false;
        controle  = DEDT.Added(DEDX.Multiplied(solution));
        if (std::abs(controle(1)) > tolerances(1) || std::abs(controle(2)) > tolerances(2)
            || std::abs(controle(3)) > tolerances(3) || std::abs(controle(4)) > tolerances(4))
        {
#ifdef OCCT_DEBUG
          std::cout << "Cheminement : echec calcul des derivees" << std::endl;
#endif
          istangent = true;
        }
      }
    }

    if (!istangent)
    {
      tg1.SetLinearForm(solution(1), d1u1, solution(2), d1v1);
      tg2.SetLinearForm(solution(3), d1u2, solution(4), d1v2);
      tg12d.SetCoord(solution(1), solution(2));
      tg22d.SetCoord(solution(3), solution(4));
    }

    // update of maxang

    if (ray1 > 0.)
    {
      ns1.Reverse();
    }
    if (ray2 > 0.)
    {
      ns2.Reverse();
    }
    Cosa = ns1.Dot(ns2);
    Sina = np.Dot(ns1.Crossed(ns2));
    if (choix % 2 != 0)
    {
      Sina = -Sina; // nplan is changed in -nplan
    }

    if (Cosa > 1.)
    {
      Cosa = 1.;
      Sina = 0.;
    }
    Angle = std::acos(Cosa);

    // Reframing on  ]-pi/2, 3pi/2]
    if (Sina < 0.)
    {
      if (Cosa > 0.)
      {
        Angle = -Angle;
      }
      else
      {
        Angle = 2. * M_PI - Angle;
      }
    }

    //    std::cout << "Angle : " <<Angle << std::endl;
    //    if ((Angle < 0) || (Angle > M_PI)) {
    //      std::cout << "t = " << param << std::endl;
    //    }

    if (std::abs(Angle) > maxang)
    {
      maxang = std::abs(Angle);
    }
    if (std::abs(Angle) < minang)
    {
      minang = std::abs(Angle);
    }
    distmin = std::min(distmin, pts1.Distance(pts2));

    return Ok;
  }
  istangent = true;
  return false;
}

//=================================================================================================

double BlendFunc_ConstRad::GetMinimalDistance() const
{
  return distmin;
}

//=================================================================================================

bool BlendFunc_ConstRad::Value(const math_Vector& X, math_Vector& F)
{
  const bool Ok = ComputeValues(X, 0);
  F             = E;
  return Ok;
}

//=================================================================================================

bool BlendFunc_ConstRad::Derivatives(const math_Vector& X, math_Matrix& D)
{
  const bool Ok = ComputeValues(X, 1);
  D             = DEDX;
  return Ok;
}

//=================================================================================================

bool BlendFunc_ConstRad::Values(const math_Vector& X, math_Vector& F, math_Matrix& D)
{
  const bool Ok = ComputeValues(X, 1);
  F             = E;
  D             = DEDX;
  return Ok;
}

//=================================================================================================

const gp_Pnt& BlendFunc_ConstRad::PointOnS1() const
{
  return pts1;
}

//=================================================================================================

const gp_Pnt& BlendFunc_ConstRad::PointOnS2() const
{
  return pts2;
}

//=================================================================================================

bool BlendFunc_ConstRad::IsTangencyPoint() const
{
  return istangent;
}

//=================================================================================================

const gp_Vec& BlendFunc_ConstRad::TangentOnS1() const
{
  if (istangent)
  {
    throw Standard_DomainError("BlendFunc_ConstRad::TangentOnS1");
  }
  return tg1;
}

//=================================================================================================

const gp_Vec& BlendFunc_ConstRad::TangentOnS2() const
{
  if (istangent)
  {
    throw Standard_DomainError("BlendFunc_ConstRad::TangentOnS2");
  }
  return tg2;
}

//=================================================================================================

const gp_Vec2d& BlendFunc_ConstRad::Tangent2dOnS1() const
{
  if (istangent)
  {
    throw Standard_DomainError("BlendFunc_ConstRad::Tangent2dOnS1");
  }
  return tg12d;
}

//=================================================================================================

const gp_Vec2d& BlendFunc_ConstRad::Tangent2dOnS2() const
{
  if (istangent)
  {
    throw Standard_DomainError("BlendFunc_ConstRad::Tangent2dOnS2");
  }
  return tg22d;
}

//=================================================================================================

void BlendFunc_ConstRad::Tangent(const double U1,
                                 const double V1,
                                 const double U2,
                                 const double V2,
                                 gp_Vec&      TgF,
                                 gp_Vec&      TgL,
                                 gp_Vec&      NmF,
                                 gp_Vec&      NmL) const
{
  gp_Pnt Center;
  gp_Vec ns1;

  if ((U1 != xval(1)) || (V1 != xval(2)) || (U2 != xval(3)) || (V2 != xval(4)))
  {
    gp_Vec d1u, d1v;
    gp_Pnt bid;
    surf1->D1(U1, V1, bid, d1u, d1v);
    NmF = ns1 = d1u.Crossed(d1v);
    surf2->D1(U2, V2, bid, d1u, d1v);
    NmL = d1u.Crossed(d1v);
  }
  else
  {
    NmF = ns1 = nsurf1;
    NmL       = nsurf2;
  }

  ns1 = UnitNormalOf(ns1).Normal;
  Center.SetXYZ(pts1.XYZ() + ray1 * ns1.XYZ());

  // the tangents of the circle of the ball at its ends, about its plane made direct
  const gp_Vec aGuide = choix % 2 == 1 ? -nplan : nplan;
  const gp_Vec aNp =
    CirclePlaneOf(gp_Vec(Center, pts1), gp_Vec(Center, pts2), nullptr, nullptr, {aGuide, {}, {}}).N;
  TgF = aNp.Crossed(gp_Vec(Center, pts1));
  TgL = aNp.Crossed(gp_Vec(Center, pts2));
}

//=================================================================================================

bool BlendFunc_ConstRad::TwistOnS1() const
{
  if (istangent)
  {
    throw Standard_DomainError("BlendFunc_ConstRad::TwistOnS1");
  }
  return tg1.Dot(nplan) < 0.;
}

//=================================================================================================

bool BlendFunc_ConstRad::TwistOnS2() const
{
  if (istangent)
  {
    throw Standard_DomainError("BlendFunc_ConstRad::TwistOnS2");
  }
  return tg2.Dot(nplan) < 0.;
}

//=================================================================================================

void BlendFunc_ConstRad::Section(const double Param,
                                 const double U1,
                                 const double V1,
                                 const double U2,
                                 const double V2,
                                 double&      Pdeb,
                                 double&      Pfin,
                                 gp_Circ&     C)
{
  gp_Pnt Center;
  gp_Vec ns1, np;

  math_Vector X(1, 4);
  X(1)       = U1;
  X(2)       = V1;
  X(3)       = U2;
  X(4)       = V2;
  double prm = Param;

  ComputeValues(X, 0, true, prm);

  ns1 = nsurf1;
  np  = nplan;

  ns1 = UnitNormalOf(ns1).Normal;
  Center.SetXYZ(pts1.XYZ() + ray1 * ns1.XYZ());

  // ns1 is oriented from the center to pts1,

  if (ray1 > 0.)
  {
    ns1.Reverse();
  }
  if (choix % 2 != 0)
  {
    np.Reverse();
  }
  np = CirclePlaneOf(ns1, gp_Vec(Center, pts2), nullptr, nullptr, {np, {}, {}}).N;
  C.SetRadius(std::abs(ray1));
  C.SetPosition(gp_Ax2(Center, np, ns1));
  Pdeb = 0.;
  Pfin = ElCLib::Parameter(C, pts2);
  // Test negative and almost null angles : Singular Case
  if (Pfin > 1.5 * M_PI)
  {
    np.Reverse();
    C.SetPosition(gp_Ax2(Center, np, ns1));
    Pfin = ElCLib::Parameter(C, pts2);
  }
  if (Pfin < Precision::PConfusion())
  {
    Pfin += Precision::PConfusion();
  }
}

//=================================================================================================

bool BlendFunc_ConstRad::IsRational() const
{
  if (!mySFamily.IsCircle())
    return true;
  return (mySShape == BlendFunc_Rational || mySShape == BlendFunc_QuasiAngular);
}

//=================================================================================================

double BlendFunc_ConstRad::GetSectionSize() const
{
  return maxang * std::abs(ray1);
}

//=================================================================================================

void BlendFunc_ConstRad::GetMinimalWeight(NCollection_Array1<double>& Weigths) const
{
  if (!mySFamily.IsCircle())
  {
    BlendFunc::FamilyMinimalWeights(mySFamily, maxang, Weigths);
    return;
  }
  BlendFunc::GetMinimalWeights(mySShape, myTConv, minang, maxang, Weigths);
  // It is supposed that it does not depend on the Radius!
}

//=================================================================================================

int BlendFunc_ConstRad::NbIntervals(const GeomAbs_Shape S) const
{
  return curv->NbIntervals(BlendFunc::NextShape(S));
}

//=================================================================================================

void BlendFunc_ConstRad::Intervals(NCollection_Array1<double>& T, const GeomAbs_Shape S) const
{
  curv->Intervals(T, BlendFunc::NextShape(S));
}

//=================================================================================================

void BlendFunc_ConstRad::GetShape(int& NbPoles, int& NbKnots, int& Degree, int& NbPoles2d)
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
// purpose  : Determine Tolerances used for approximations.
//=======================================================================
void BlendFunc_ConstRad::GetTolerance(const double BoundTol,
                                      const double SurfTol,
                                      const double AngleTol,
                                      math_Vector& Tol3d,
                                      math_Vector& Tol1d) const
{
  int    low = Tol3d.Lower(), up = Tol3d.Upper();
  double Tol;
  Tol = GeomFill::GetTolerance(myTConv, minang, std::abs(ray1), AngleTol, SurfTol);
  Tol1d.Init(SurfTol);
  Tol3d.Init(SurfTol);
  // the second pole of a curvature-continuous section stands a share Leg of the way to the meeting
  // of the tangents: the angle of the section at its contact points is held by that much less of a
  // distance
  const double lever = mySFamily.Kind == BlendFunc_CurvatureContinuousSection ? mySFamily.Leg : 1.0;
  Tol3d(low + 1) = Tol3d(up - 1) = std::min(lever * Tol, SurfTol);
  Tol3d(low) = Tol3d(up) = std::min(Tol, BoundTol);
}

//=================================================================================================

void BlendFunc_ConstRad::Knots(NCollection_Array1<double>& TKnots)
{
  GeomFill::Knots(myTConv, TKnots);
}

//=================================================================================================

void BlendFunc_ConstRad::Mults(NCollection_Array1<int>& TMults)
{
  if (!mySFamily.IsCircle())
  {
    BlendFunc::FamilyMults(mySFamily, TMults);
    return;
  }
  GeomFill::Mults(myTConv, TMults);
}

//=================================================================================================

void BlendFunc_ConstRad::Section(const Blend_Point&            P,
                                 NCollection_Array1<gp_Pnt>&   Poles,
                                 NCollection_Array1<gp_Pnt2d>& Poles2d,
                                 NCollection_Array1<double>&   Weights)
{
  gp_Pnt Center;
  gp_Vec ns1, ns2, np;

  math_Vector X(1, 4);
  double      prm = P.Parameter();

  int low = Poles.Lower();
  int upp = Poles.Upper();

  P.ParametersOnS1(X(1), X(2));
  P.ParametersOnS2(X(3), X(4));

  ComputeValues(X, 0, true, prm);
  distmin = std::min(distmin, pts1.Distance(pts2));

  // ns1, ns2, np are copied locally to avoid crushing the fields !
  ns1 = nsurf1;
  ns2 = nsurf2;
  np  = nplan;

  Poles2d(Poles2d.Lower()).SetCoord(X(1), X(2));
  Poles2d(Poles2d.Upper()).SetCoord(X(3), X(4));

  if (mySShape == BlendFunc_Linear)
  {
    Poles(low)   = pts1;
    Poles(upp)   = pts2;
    Weights(low) = 1.0;
    Weights(upp) = 1.0;
    return;
  }

  ns1 = UnitNormalOf(ns1).Normal;
  ns2 = UnitNormalOf(ns2).Normal;

  Center.SetXYZ(pts1.XYZ() + ray1 * ns1.XYZ());

  // ns1 (resp. ns2) is oriented from center to pts1 (resp. pts2),
  // and the triedron ns1, ns2 and the plane of the circle of the ball is direct.

  if (ray1 > 0.)
  {
    ns1.Reverse();
  }
  if (ray2 > 0.)
  {
    ns2.Reverse();
  }
  if (choix % 2 != 0)
  {
    np.Reverse();
  }
  np = CirclePlaneOf(ns1, ns2, nullptr, nullptr, {np, {}, {}}).N;

  BlendFunc_SectionContacts contacts0;
  contacts0.First = {surf1.get(), X(1), X(2), 0.0, 0.0, 0.0, 0.0};
  contacts0.Last  = {surf2.get(), X(3), X(4), 0.0, 0.0, 0.0, 0.0};
  BlendFunc::SectionOf(mySFamily,
                       myTConv,
                       ns1,
                       ns2,
                       np,
                       pts1,
                       pts2,
                       std::abs(ray1),
                       Center,
                       Poles,
                       Weights,
                       &contacts0);
}

//=================================================================================================

bool BlendFunc_ConstRad::Section(const Blend_Point&            P,
                                 NCollection_Array1<gp_Pnt>&   Poles,
                                 NCollection_Array1<gp_Vec>&   DPoles,
                                 NCollection_Array1<gp_Pnt2d>& Poles2d,
                                 NCollection_Array1<gp_Vec2d>& DPoles2d,
                                 NCollection_Array1<double>&   Weights,
                                 NCollection_Array1<double>&   DWeights)
{
  gp_Vec ns1, ns2, np, dnp, dnorm1w, dnorm2w, tgc;

  gp_Pnt      Center;
  math_Vector sol(1, 4), secmember(1, 4);

  double prm   = P.Parameter();
  int    low   = Poles.Lower();
  int    upp   = Poles.Upper();
  bool   istgt = true;

  P.ParametersOnS1(sol(1), sol(2));
  P.ParametersOnS2(sol(3), sol(4));

  // Calculation of equations
  ComputeValues(sol, 1, true, prm);
  distmin = std::min(distmin, pts1.Distance(pts2));

  // ns1, ns2, np are copied locally to avoid crushing the fields !
  ns1 = nsurf1;
  ns2 = nsurf2;
  np  = nplan;
  dnp = dnplan;

  if (!pts1.IsEqual(pts2, 1.e-4))
  {

    // Calculation of derivates Processing Normal
    math_Gauss Resol(DEDX, 1.e-9);

    if (Resol.IsDone())
    {
      Resol.Solve(-DEDT, secmember);
      istgt = false;
    }
  }

  if (istgt)
  {
    math_SVD SingRS(DEDX);
    if (SingRS.IsDone())
    {
      SingRS.Solve(-DEDT, secmember, 1.e-6);
      istgt = false;
    }
  }

  if (!istgt)
  {
    tg1.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
    tg2.SetLinearForm(secmember(3), d1u2, secmember(4), d1v2);

    dnorm1w.SetLinearForm(secmember(1), dndu1, secmember(2), dndv1, dn1w);
    dnorm2w.SetLinearForm(secmember(3), dndu2, secmember(4), dndv2, dn2w);
  }

  // Tops 2d
  Poles2d(Poles2d.Lower()).SetCoord(sol(1), sol(2));
  Poles2d(Poles2d.Upper()).SetCoord(sol(3), sol(4));
  if (!istgt)
  {
    DPoles2d(Poles2d.Lower()).SetCoord(secmember(1), secmember(2));
    DPoles2d(Poles2d.Upper()).SetCoord(secmember(3), secmember(4));
  }

  // the linear case is processed...
  if (mySShape == BlendFunc_Linear)
  {
    Poles(low)   = pts1;
    Poles(upp)   = pts2;
    Weights(low) = 1.0;
    Weights(upp) = 1.0;
    if (!istgt)
    {
      DPoles(low)   = tg1;
      DPoles(upp)   = tg2;
      DWeights(low) = 0.0;
      DWeights(upp) = 0.0;
    }
    return (!istgt);
  }

  // Case of the circle
  ns1 = UnitNormalOf(ns1).Normal;
  ns2 = UnitNormalOf(ns2).Normal;

  Center.SetXYZ(pts1.XYZ() + ray1 * ns1.XYZ());
  if (!istgt)
  {
    tgc.SetLinearForm(ray1, dnorm1w, tg1); //  = tg1.Added(ray1*dn1w);
  }

  // ns1 is oriented from the center to pts1, and ns2 from the center to pts2
  // and the trihedron ns1, ns2 and the plane of the circle of the ball is direct

  if (ray1 > 0.)
  {
    ns1.Reverse();
    if (!istgt)
    {
      dnorm1w.Reverse();
    }
  }
  if (ray2 > 0.)
  {
    ns2.Reverse();
    if (!istgt)
    {
      dnorm2w.Reverse();
    }
  }
  if (choix % 2 != 0)
  {
    np.Reverse();
    dnp.Reverse();
  }
  {
    const gp_Vec      aD[2] = {dnorm1w, dnorm2w};
    const CirclePlane aP    = CirclePlaneOf(ns1, ns2, istgt ? nullptr : aD, nullptr, {np, dnp, {}});
    np                      = aP.N;
    dnp                     = aP.DN;
  }

  BlendFunc_SectionContacts contacts0;
  contacts0.First = {surf1.get(), sol(1), sol(2), 0.0, 0.0, 0.0, 0.0};
  contacts0.Last  = {surf2.get(), sol(3), sol(4), 0.0, 0.0, 0.0, 0.0};
  BlendFunc_SectionContacts contacts;
  contacts.First = {surf1.get(), sol(1), sol(2), secmember(1), secmember(2), 0.0, 0.0};
  contacts.Last  = {surf2.get(), sol(3), sol(4), secmember(3), secmember(4), 0.0, 0.0};
  if (!istgt)
  {
    return BlendFunc::SectionOf(mySFamily,
                                myTConv,
                                ns1,
                                ns2,
                                dnorm1w,
                                dnorm2w,
                                np,
                                dnp,
                                pts1,
                                pts2,
                                tg1,
                                tg2,
                                std::abs(ray1),
                                0,
                                Center,
                                tgc,
                                Poles,
                                DPoles,
                                Weights,
                                DWeights,
                                &contacts);
  }
  else
  {
    BlendFunc::SectionOf(mySFamily,
                         myTConv,
                         ns1,
                         ns2,
                         np,
                         pts1,
                         pts2,
                         std::abs(ray1),
                         Center,
                         Poles,
                         Weights,
                         &contacts0);
    return false;
  }
}

//=================================================================================================

bool BlendFunc_ConstRad::Section(const Blend_Point&            P,
                                 NCollection_Array1<gp_Pnt>&   Poles,
                                 NCollection_Array1<gp_Vec>&   DPoles,
                                 NCollection_Array1<gp_Vec>&   D2Poles,
                                 NCollection_Array1<gp_Pnt2d>& Poles2d,
                                 NCollection_Array1<gp_Vec2d>& DPoles2d,
                                 NCollection_Array1<gp_Vec2d>& D2Poles2d,
                                 NCollection_Array1<double>&   Weights,
                                 NCollection_Array1<double>&   DWeights,
                                 NCollection_Array1<double>&   D2Weights)
{
  gp_Vec ns1, ns2, np, dnp, d2np, dnorm1w, dnorm2w, d2norm1w, d2norm2w;
  gp_Vec tgc, dtgc, dtg1, dtg2, temp, tempbis;

  gp_Pnt      Center;
  math_Vector X(1, 4), sol(1, 4), secmember(1, 4);
  math_Matrix D2DXdSdt(1, 4, 1, 4);

  double prm   = P.Parameter();
  int    low   = Poles.Lower();
  int    upp   = Poles.Upper();
  bool   istgt = true;

  P.ParametersOnS1(X(1), X(2));
  P.ParametersOnS2(X(3), X(4));

  /*  Pour debuger par des D.F
  #ifdef OCCT_DEBUG
    double deltat = 1.e-7;
    if (prm==tcurv->LastParameter()){deltat *= -1;} //Pour les discont
    double deltaX = 1.e-7;
    double seuil = 1.e-3;
    int ii, jj;
    gp_Vec d_plan, d1, d2, pdiff;
    math_Matrix M(1,4,1,4), MDiff(1,4,1,4);
    math_Matrix Mu1(1,4,1,4), Mv1(1,4,1,4);
    math_Matrix Mu2(1,4,1,4), Mv2(1,4,1,4);
    math_Vector V(1,4), VDiff(1,4),dx(1,4);

    dx = X;
    dx(1)+=deltaX;
    ComputeValues(dx, 1, true, prm );
    Mu1 = DEDX;

    dx = X;
    dx(2)+=deltaX;
    ComputeValues(dx, 1, true, prm);
    Mv1 = DEDX;

    dx = X;
    dx(3)+=deltaX;
    ComputeValues(dx, 1, true, prm  );
    Mu2 = DEDX;

    dx = X;
    dx(4)+=deltaX;
    ComputeValues(dx, 1,  true, prm );
    Mv2 = DEDX;

    ComputeValues(X, 1, true, prm+deltat);
    M = DEDX;
    V = DEDT;
    d_plan = dnplan;
    d1 = dn1w;
    d2 = dn2w;
  # endif
  */

  // Calculation of equations
  ComputeValues(X, 2, true, prm);
  distmin = std::min(distmin, pts1.Distance(pts2));

  /*
  #ifdef OCCT_DEBUG
    MDiff = (M - DEDX)*(1/deltat);
    VDiff = (V - DEDT)*(1/deltat);

    pdiff = (d_plan - dnplan)*(1/deltat);
    if ((pdiff-d2nplan).Magnitude() > seuil*(pdiff.Magnitude()+1))
      {
        std::cout << "d2nplan = (" << d2nplan.X() << ","<< d2nplan.Y() << ","<< d2nplan.Z() <<
  ")"<<std::endl; std::cout << "Diff fi = (" << pdiff.X() << ","<<  pdiff.Y() << ","<<  pdiff.Z() <<
  ")"<<std::endl;
      }

    pdiff = (d1 - dn1w)*(1/deltat);
    if ((pdiff-d2n1w).Magnitude() > seuil*(pdiff.Magnitude()+1))
      {
        std::cout << "d2n1w   = (" << d2n1w.X() << ","<< d2n1w.Y() << ","<< d2n1w.Z() <<
  ")"<<std::endl; std::cout << "Diff fi = (" << pdiff.X() << ","<<  pdiff.Y() << ","<<  pdiff.Z() <<
  ")"<<std::endl;
      }
    pdiff = (d2 - dn2w)*(1/deltat);
    if ((pdiff-d2n2w).Magnitude() > seuil*(pdiff.Magnitude()+1))
      {
        std::cout << "d2n2w   = (" << d2n2w.X() << ","<< d2n2w.Y() << ","<< d2n2w.Z() <<
  ")"<<std::endl; std::cout << "Diff fi = (" << pdiff.X() << ","<<  pdiff.Y() << ","<<  pdiff.Z() <<
  ")"<<std::endl;
      }

    for ( ii=1; ii<=4; ii++) {
      if (std::abs(VDiff(ii)-D2EDT2(ii)) > seuil*(std::abs(D2EDT2(ii))+1))
        {
        std::cout << "erreur sur D2EDT2 : "<< ii << std::endl;
            std::cout << D2EDT2(ii) << " D.F = " << VDiff(ii) << std::endl;
      }
      for (jj=1; jj<=4; jj++) {
        if (std::abs(MDiff(ii,jj)-D2EDXDT(ii, jj)) >
            1.e-3*(std::abs(D2EDXDT(ii, jj))+1.e-2))
            {
          std::cout << "erreur sur D2EDXDT : "<< ii << " , " << jj << std::endl;
          std::cout << D2EDXDT(ii,jj) << " D.F = " << MDiff(ii,jj) << std::endl;
            }
      }
    }
  // Test de D2EDX2 en u1
    MDiff = (Mu1 - DEDX)/deltaX;
    for (ii=1; ii<=4; ii++) {
      for (jj=1; jj<=4; jj++) {
        if (std::abs(MDiff(ii,jj)-D2EDX2(ii, jj, 1)) >
        seuil*(std::abs(D2EDX2(ii, jj, 1))+1))
      {
        std::cout << "erreur sur D2EDX2 : "<< ii << " , " << jj << " , " << 1 << std::endl;
        std::cout << D2EDX2(ii,jj, 1) << " D.F = " << MDiff(ii,jj) << std::endl;
      }
      }
    }

  // Test de D2EDX2 en v1
    MDiff = (Mv1 - DEDX)/deltaX;
    for (ii=1; ii<=4; ii++) {
      for (jj=1; jj<=4; jj++) {
        if (std::abs(MDiff(ii,jj)-D2EDX2(ii, jj, 2)) >
        seuil*(std::abs(D2EDX2(ii, jj, 2))+1))
      {
        std::cout << "erreur sur D2EDX2 : "<< ii << " , " << jj << " , " << 2 << std::endl;
        std::cout << D2EDX2(ii,jj, 2) << " D.F = " << MDiff(ii,jj) << std::endl;
      }
      }
    }
  // Test de D2EDX2 en u2
    MDiff = (Mu2 - DEDX)/deltaX;
    for (ii=1; ii<=4; ii++) {
      for (jj=1; jj<=4; jj++) {
        if (std::abs(MDiff(ii,jj)-D2EDX2(ii, jj, 3)) >
        seuil*(std::abs(D2EDX2(ii, jj, 3))+1))
      {
        std::cout << "erreur sur D2EDX2 : "<< ii << " , " << jj << " , " << 3 << std::endl;
        std::cout << D2EDX2(ii,jj, 3) << " D.F = " << MDiff(ii,jj) << std::endl;
      }
      }
    }

  // Test de D2EDX2 en v2
    MDiff = (Mv2 - DEDX)/deltaX;
    for (ii=1; ii<=4; ii++) {
      for (jj=1; jj<=4; jj++) {
        if (std::abs(MDiff(ii,jj)-D2EDX2(ii, jj, 4)) >
        seuil*(std::abs(D2EDX2(ii, jj, 4))+1))
      {
        std::cout << "erreur sur D2EDX2 : "<< ii << " , " << jj << " , " << 4 << std::endl;
        std::cout << D2EDX2(ii,jj, 4) << " D.F = " << MDiff(ii,jj) << std::endl;
      }
      }
    }

  #endif
  */
  // ns1, ns2, np are copied locally to avois crushing the fields !
  ns1  = nsurf1;
  ns2  = nsurf2;
  np   = nplan;
  dnp  = dnplan;
  d2np = d2nplan;

  // Calculation of derivatives

  if (!pts1.IsEqual(pts2, 1.e-4))
  {
    math_Gauss Resol(DEDX, 1.e-9); // Precise tolerance !!!!!
    // Calculation of derivatives Processing Normal
    if (Resol.IsDone())
    {
      Resol.Solve(-DEDT, sol);
      D2EDX2.Multiply(sol, D2DXdSdt);
      secmember = -(D2EDT2 + (2 * D2EDXDT + D2DXdSdt) * sol);
      Resol.Solve(secmember);
      istgt = false;
    }
  }

  if (istgt)
  {
    math_SVD    SingRS(DEDX);
    math_Vector Vbis(1, 4);
    if (SingRS.IsDone())
    {
      SingRS.Solve(-DEDT, sol, 1.e-6);
      D2EDX2.Multiply(sol, D2DXdSdt);
      Vbis = -(D2EDT2 + (2 * D2EDXDT + D2DXdSdt) * sol);
      SingRS.Solve(Vbis, secmember, 1.e-6);
      istgt = false;
    }
  }

  if (!istgt)
  {
    tg1.SetLinearForm(sol(1), d1u1, sol(2), d1v1);
    tg2.SetLinearForm(sol(3), d1u2, sol(4), d1v2);

    dnorm1w.SetLinearForm(sol(1), dndu1, sol(2), dndv1, dn1w);
    dnorm2w.SetLinearForm(sol(3), dndu2, sol(4), dndv2, dn2w);
    temp.SetLinearForm(sol(1) * sol(1), d2u1, 2 * sol(1) * sol(2), d2uv1, sol(2) * sol(2), d2v1);

    dtg1.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1, temp);

    temp.SetLinearForm(sol(3) * sol(3), d2u2, 2 * sol(3) * sol(4), d2uv2, sol(4) * sol(4), d2v2);
    dtg2.SetLinearForm(secmember(3), d1u2, secmember(4), d1v2, temp);

    temp.SetLinearForm(sol(1) * sol(1),
                       d2ndu1,
                       2 * sol(1) * sol(2),
                       d2nduv1,
                       sol(2) * sol(2),
                       d2ndv1);

    tempbis.SetLinearForm(2 * sol(1), d2ndtu1, 2 * sol(2), d2ndtv1, d2n1w);
    temp += tempbis;
    d2norm1w.SetLinearForm(secmember(1), dndu1, secmember(2), dndv1, temp);

    temp.SetLinearForm(sol(3) * sol(3),
                       d2ndu2,
                       2 * sol(3) * sol(4),
                       d2nduv2,
                       sol(4) * sol(4),
                       d2ndv2);
    tempbis.SetLinearForm(2 * sol(3), d2ndtu2, 2 * sol(4), d2ndtv2, d2n2w);
    temp += tempbis;
    d2norm2w.SetLinearForm(secmember(3), dndu2, secmember(4), dndv2, temp);
  }

  // Tops 2d
  Poles2d(Poles2d.Lower()).SetCoord(X(1), X(2));
  Poles2d(Poles2d.Upper()).SetCoord(X(3), X(4));
  if (!istgt)
  {
    DPoles2d(Poles2d.Lower()).SetCoord(sol(1), sol(2));
    DPoles2d(Poles2d.Upper()).SetCoord(sol(3), sol(4));
    D2Poles2d(Poles2d.Lower()).SetCoord(secmember(1), secmember(2));
    D2Poles2d(Poles2d.Upper()).SetCoord(secmember(3), secmember(4));
  }

  // linear case is processed...
  if (mySShape == BlendFunc_Linear)
  {
    Poles(low)   = pts1;
    Poles(upp)   = pts2;
    Weights(low) = 1.0;
    Weights(upp) = 1.0;
    if (!istgt)
    {
      DPoles(low)    = tg1;
      DPoles(upp)    = tg2;
      D2Poles(low)   = dtg1;
      D2Poles(upp)   = dtg2;
      DWeights(low)  = 0.0;
      DWeights(upp)  = 0.0;
      D2Weights(low) = 0.0;
      D2Weights(upp) = 0.0;
    }
    return (!istgt);
  }

  // Case of circle
  ns1 = UnitNormalOf(ns1).Normal;
  ns2 = UnitNormalOf(ns2).Normal;

  Center.SetXYZ(pts1.XYZ() + ray1 * ns1.XYZ());
  if (!istgt)
  {
    tgc.SetLinearForm(ray1, dnorm1w, tg1);
    dtgc.SetLinearForm(ray1, d2norm1w, dtg1);
  }

  // ns1 is oriented from the center to pts1 and ns2 from the center to pts2
  // the trihedron ns1, ns2 and the plane of the circle of the ball is direct

  if (ray1 > 0.)
  {
    ns1.Reverse();
    if (!istgt)
    {
      dnorm1w.Reverse();
      d2norm1w.Reverse();
    }
  }
  if (ray2 > 0.)
  {
    ns2.Reverse();
    if (!istgt)
    {
      dnorm2w.Reverse();
      d2norm2w.Reverse();
    }
  }
  if (choix % 2 != 0)
  {
    np.Reverse();
    dnp.Reverse();
    d2np.Reverse();
  }
  {
    const gp_Vec      aD[2]  = {dnorm1w, dnorm2w};
    const gp_Vec      aDD[2] = {d2norm1w, d2norm2w};
    const CirclePlane aP =
      CirclePlaneOf(ns1, ns2, istgt ? nullptr : aD, istgt ? nullptr : aDD, {np, dnp, d2np});
    np   = aP.N;
    dnp  = aP.DN;
    d2np = aP.D2N;
  }

  BlendFunc_SectionContacts contacts0;
  contacts0.First = {surf1.get(), X(1), X(2), 0.0, 0.0, 0.0, 0.0};
  contacts0.Last  = {surf2.get(), X(3), X(4), 0.0, 0.0, 0.0, 0.0};
  BlendFunc_SectionContacts contacts;
  contacts.First = {surf1.get(), X(1), X(2), sol(1), sol(2), secmember(1), secmember(2)};
  contacts.Last  = {surf2.get(), X(3), X(4), sol(3), sol(4), secmember(3), secmember(4)};
  if (!istgt)
  {
    return BlendFunc::SectionOf(mySFamily,
                                myTConv,
                                ns1,
                                ns2,
                                dnorm1w,
                                dnorm2w,
                                d2norm1w,
                                d2norm2w,
                                np,
                                dnp,
                                d2np,
                                pts1,
                                pts2,
                                tg1,
                                tg2,
                                dtg1,
                                dtg2,
                                std::abs(ray1),
                                0,
                                0,
                                Center,
                                tgc,
                                dtgc,
                                Poles,
                                DPoles,
                                D2Poles,
                                Weights,
                                DWeights,
                                D2Weights,
                                &contacts);
  }
  else
  {
    BlendFunc::SectionOf(mySFamily,
                         myTConv,
                         ns1,
                         ns2,
                         np,
                         pts1,
                         pts2,
                         std::abs(ray1),
                         Center,
                         Poles,
                         Weights,
                         &contacts0);
    return false;
  }
}

//=================================================================================================

gp_Ax1 BlendFunc_ConstRad::AxeRot(const double Prm)
{
  gp_Ax1 axrot;
  gp_Vec dirax, d1gui, d2gui, np, dnp;
  gp_Pnt oriax, ptgui;

  curv->D2(Prm, ptgui, d1gui, d2gui);

  double normtg = d1gui.Magnitude();
  np            = d1gui.Normalized();
  dnp.SetLinearForm(1. / normtg, d2gui, -1. / normtg * (np.Dot(d2gui)), np);

  dirax = np.Crossed(dnp);
  if (dirax.Magnitude() >= gp::Resolution())
  {

    axrot.SetDirection(dirax);
  }
  else
  {
    axrot.SetDirection(np); // To avoid stop
  }
  if (dnp.Magnitude() >= gp::Resolution())
  {
    oriax.SetXYZ(ptgui.XYZ() + (normtg / dnp.Magnitude()) * dnp.Normalized().XYZ());
  }
  else
  {
    oriax.SetXYZ(ptgui.XYZ());
  }
  axrot.SetLocation(oriax);
  return axrot;
}

void BlendFunc_ConstRad::Resolution(const int    IC2d,
                                    const double Tol,
                                    double&      TolU,
                                    double&      TolV) const
{
  if (IC2d == 1)
  {
    TolU = surf1->UResolution(Tol);
    TolV = surf1->VResolution(Tol);
  }
  else
  {
    TolU = surf2->UResolution(Tol);
    TolV = surf2->VResolution(Tol);
  }
}
