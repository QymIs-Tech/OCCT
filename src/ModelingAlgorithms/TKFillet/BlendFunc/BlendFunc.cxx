// Created on: 1995-10-04
// Created by: Jacques GOUSSARD
// Copyright (c) 1995-1999 Matra Datavision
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

// 09/09/1996 PMN Ajout des methodes GetCircle et GetTolerance.
// 30/12/1996 PMN Ajout de GetMinimalWeight
// 23/09/1997 PMN Supprimme GetCircle et GetTol (passe dans GeomFill)

#include <BlendFunc.hxx>

#include <cmath>

#include <Adaptor3d_Surface.hxx>
#include <CSLib.hxx>
#include <CSLib_NormalStatus.hxx>
#include <Geom_Circle.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <GeomConvert.hxx>
#include <GeomFill.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <Precision.hxx>
#include <NCollection_Array2.hxx>

//=================================================================================================

void BlendFunc::GetShape(const BlendFunc_SectionShape  SShape,
                         const double                  MaxAng,
                         int&                          NbPoles,
                         int&                          NbKnots,
                         int&                          Degree,
                         Convert_ParameterisationType& TConv)
{
  switch (SShape)
  {
    case BlendFunc_Rational: {
      int NbSpan = (int)(std::ceil(3. * std::abs(MaxAng) / 2. / M_PI));
      NbPoles    = 2 * NbSpan + 1;
      NbKnots    = NbSpan + 1;
      Degree     = 2;
      if (NbSpan == 1)
      {
        TConv = Convert_TgtThetaOver2_1;
      }
      else
      { // QuasiAngular affin d'etre C1 (et meme beaucoup plus)
        NbPoles = 7;
        NbKnots = 2;
        Degree  = 6;
        TConv   = Convert_QuasiAngular;
      }
    }
    break;
    case BlendFunc_QuasiAngular: {
      NbPoles = 7;
      NbKnots = 2;
      Degree  = 6;
      TConv   = Convert_QuasiAngular;
    }
    break;
    case BlendFunc_Polynomial: {
      NbPoles = 8;
      NbKnots = 2;
      Degree  = 7;
      TConv   = Convert_Polynomial;
    }
    break;
    case BlendFunc_Linear: {
      NbPoles = 2;
      NbKnots = 2;
      Degree  = 1;
    }
    break;
  }
}

//=======================================================================
// function : GetMinimalWeights
// purpose  : On suppose les extremum de poids sont obtenus pour les
//           extremums d'angles (A verifier eventuelement pour Quasi-Angular)
//=======================================================================

void BlendFunc::GetMinimalWeights(const BlendFunc_SectionShape       SShape,
                                  const Convert_ParameterisationType TConv,
                                  const double                       MinAng,
                                  const double                       MaxAng,
                                  NCollection_Array1<double>&        Weights)

{
  switch (SShape)
  {
    case BlendFunc_Polynomial:
    case BlendFunc_Linear: {
      Weights.Init(1);
    }
    break;
    case BlendFunc_Rational:
    case BlendFunc_QuasiAngular: {
      gp_Ax2                         popAx2(gp_Pnt(0, 0, 0), gp_Dir(gp_Dir::D::Z));
      gp_Circ                        C(popAx2, 1);
      occ::handle<Geom_TrimmedCurve> Sect1 = new Geom_TrimmedCurve(new Geom_Circle(C), 0., MaxAng);
      occ::handle<Geom_BSplineCurve> CtoBspl = GeomConvert::CurveToBSplineCurve(Sect1, TConv);
      Weights.Assign(CtoBspl->WeightsArray());

      double                         angle_min = std::max(Precision::PConfusion(), MinAng);
      occ::handle<Geom_TrimmedCurve> Sect2 =
        new Geom_TrimmedCurve(new Geom_Circle(C), 0., angle_min);
      CtoBspl                                 = GeomConvert::CurveToBSplineCurve(Sect2, TConv);
      const NCollection_Array1<double>& poids = CtoBspl->WeightsArray();

      for (int ii = Weights.Lower(); ii <= Weights.Upper(); ii++)
      {
        if (poids(ii) < Weights(ii))
        {
          Weights(ii) = poids(ii);
        }
      }
    }
    break;
  }
}

//=================================================================================================

namespace
{
//! The middle weight of a curvature-continuous section over an arc of middle weight `ArcWeight`
//! with its second pole a share `Leg` of the tangent: the shoulder of the rational quartic,
//! (8 Leg + 6 w) / (10 + 6 w), set to that of the arc, ArcWeight / (1 + ArcWeight).
double QuarticWeight(const double Leg, const double ArcWeight)
{
  return ((10.0 - 8.0 * Leg) * ArcWeight - 8.0 * Leg) / 6.0;
}

//! How the middle weight of a curvature-continuous section follows that of its arc.
double QuarticSlope(const double Leg)
{
  return (10.0 - 8.0 * Leg) / 6.0;
}

//! The pole a share `Leg` of the way from `From` to `To`.
gp_Pnt Between(const gp_Pnt& From, const gp_Pnt& To, const double Leg)
{
  return gp_Pnt(From.XYZ() + Leg * (To.XYZ() - From.XYZ()));
}

//! The derivative of the pole a share `Leg` of the way from `From` to `To`.
gp_Vec BetweenD(const gp_Vec& From, const gp_Vec& To, const double Leg)
{
  return (1.0 - Leg) * From + Leg * To;
}
} // namespace

void BlendFunc::FamilyShape(const BlendFunc_SectionFamily& Family,
                            int&                           NbPoles,
                            int&                           NbKnots,
                            int&                           Degree,
                            Convert_ParameterisationType&  TypeConv)
{
  NbPoles  = Family.Kind == BlendFunc_ConicSection ? 3 : 5;
  NbKnots  = 2;
  Degree   = NbPoles - 1;
  TypeConv = Convert_TgtThetaOver2_1;
}

//=================================================================================================

void BlendFunc::FamilyMults(const BlendFunc_SectionFamily& Family, NCollection_Array1<int>& TMults)
{
  const int ends         = Family.Kind == BlendFunc_ConicSection ? 3 : 5;
  TMults(TMults.Lower()) = ends;
  TMults(TMults.Upper()) = ends;
}

//=================================================================================================

void BlendFunc::FamilyMinimalWeights(const BlendFunc_SectionFamily& Family,
                                     const double                   AngleMax,
                                     NCollection_Array1<double>&    Weights)
{
  Weights.Init(1.0);
  if (Family.Kind == BlendFunc_ConicSection)
    Weights(Weights.Lower() + 1) = Family.Rho / (1.0 - Family.Rho);
  else
    Weights(Weights.Lower() + 2) = QuarticWeight(Family.Leg, std::cos(0.5 * AngleMax));
}

//=================================================================================================

BlendFunc_CircleSpan BlendFunc::CircleSpanOf(const NCollection_Array1<gp_Pnt>& Poles,
                                             const NCollection_Array1<double>& Weights,
                                             const NCollection_Array1<gp_Vec>* DPoles,
                                             const NCollection_Array1<double>* DWeights,
                                             const NCollection_Array1<gp_Vec>* D2Poles,
                                             const NCollection_Array1<double>* D2Weights)
{
  BlendFunc_CircleSpan arc;
  const int            l = Poles.Lower();
  for (int i = 0; i < 3; i++)
    arc.Poles[i] = Poles(l + i);
  arc.Weight = Weights(l + 1);
  if (DPoles != nullptr && DWeights != nullptr)
  {
    for (int i = 0; i < 3; i++)
      arc.DPoles[i] = (*DPoles)(l + i);
    arc.DWeight = (*DWeights)(l + 1);
    arc.Order   = 1;
  }
  if (arc.Order == 1 && D2Poles != nullptr && D2Weights != nullptr)
  {
    for (int i = 0; i < 3; i++)
      arc.D2Poles[i] = (*D2Poles)(l + i);
    arc.D2Weight = (*D2Weights)(l + 1);
    arc.Order    = 2;
  }
  return arc;
}

//=================================================================================================

void BlendFunc::FamilySection(const BlendFunc_SectionFamily& Family,
                              const BlendFunc_CircleSpan&    Arc,
                              NCollection_Array1<gp_Pnt>&    Poles,
                              NCollection_Array1<double>&    Weights,
                              NCollection_Array1<gp_Vec>*    DPoles,
                              NCollection_Array1<double>*    DWeights,
                              NCollection_Array1<gp_Vec>*    D2Poles,
                              NCollection_Array1<double>*    D2Weights)
{
  const int  l      = Poles.Lower();
  const bool first  = Arc.Order >= 1 && DPoles != nullptr && DWeights != nullptr;
  const bool second = Arc.Order >= 2 && D2Poles != nullptr && D2Weights != nullptr;
  if (Family.Kind == BlendFunc_ConicSection)
  {
    for (int i = 0; i < 3; i++)
    {
      Poles(l + i)   = Arc.Poles[i];
      Weights(l + i) = i == 1 ? Family.Rho / (1.0 - Family.Rho) : 1.0;
      if (first)
      {
        (*DPoles)(l + i)   = Arc.DPoles[i];
        (*DWeights)(l + i) = 0.0;
      }
      if (second)
      {
        (*D2Poles)(l + i)   = Arc.D2Poles[i];
        (*D2Weights)(l + i) = 0.0;
      }
    }
    return;
  }
  const double a = Family.Leg;
  Poles(l)       = Arc.Poles[0];
  Poles(l + 1)   = Between(Arc.Poles[0], Arc.Poles[1], a);
  Poles(l + 2)   = Arc.Poles[1];
  Poles(l + 3)   = Between(Arc.Poles[2], Arc.Poles[1], a);
  Poles(l + 4)   = Arc.Poles[2];
  Weights.Init(1.0);
  Weights(l + 2) = QuarticWeight(a, Arc.Weight);
  if (first)
  {
    (*DPoles)(l)     = Arc.DPoles[0];
    (*DPoles)(l + 1) = BetweenD(Arc.DPoles[0], Arc.DPoles[1], a);
    (*DPoles)(l + 2) = Arc.DPoles[1];
    (*DPoles)(l + 3) = BetweenD(Arc.DPoles[2], Arc.DPoles[1], a);
    (*DPoles)(l + 4) = Arc.DPoles[2];
    DWeights->Init(0.0);
    (*DWeights)(l + 2) = QuarticSlope(a) * Arc.DWeight;
  }
  if (second)
  {
    (*D2Poles)(l)     = Arc.D2Poles[0];
    (*D2Poles)(l + 1) = BetweenD(Arc.D2Poles[0], Arc.D2Poles[1], a);
    (*D2Poles)(l + 2) = Arc.D2Poles[1];
    (*D2Poles)(l + 3) = BetweenD(Arc.D2Poles[2], Arc.D2Poles[1], a);
    (*D2Poles)(l + 4) = Arc.D2Poles[2];
    D2Weights->Init(0.0);
    (*D2Weights)(l + 2) = QuarticSlope(a) * Arc.D2Weight;
  }
}

//=================================================================================================

void BlendFunc::SectionOf(const BlendFunc_SectionFamily&     Family,
                          const Convert_ParameterisationType TConv,
                          const gp_Vec&                      ns1,
                          const gp_Vec&                      ns2,
                          const gp_Vec&                      nplan,
                          const gp_Pnt&                      pt1,
                          const gp_Pnt&                      pt2,
                          const double                       Rayon,
                          const gp_Pnt&                      Center,
                          NCollection_Array1<gp_Pnt>&        Poles,
                          NCollection_Array1<double>&        Weights)
{
  if (Family.IsCircle())
  {
    GeomFill::GetCircle(TConv, ns1, ns2, nplan, pt1, pt2, Rayon, Center, Poles, Weights);
    return;
  }
  NCollection_Array1<gp_Pnt> q(1, 3);
  NCollection_Array1<double> qw(1, 3);
  GeomFill::GetCircle(Convert_TgtThetaOver2_1, ns1, ns2, nplan, pt1, pt2, Rayon, Center, q, qw);
  FamilySection(Family,
                CircleSpanOf(q, qw, nullptr, nullptr, nullptr, nullptr),
                Poles,
                Weights,
                nullptr,
                nullptr,
                nullptr,
                nullptr);
}

//=================================================================================================

bool BlendFunc::SectionOf(const BlendFunc_SectionFamily&     Family,
                          const Convert_ParameterisationType TConv,
                          const gp_Vec&                      ns1,
                          const gp_Vec&                      ns2,
                          const gp_Vec&                      dn1w,
                          const gp_Vec&                      dn2w,
                          const gp_Vec&                      nplan,
                          const gp_Vec&                      dnplan,
                          const gp_Pnt&                      pts1,
                          const gp_Pnt&                      pts2,
                          const gp_Vec&                      tang1,
                          const gp_Vec&                      tang2,
                          const double                       Rayon,
                          const double                       DRayon,
                          const gp_Pnt&                      Center,
                          const gp_Vec&                      DCenter,
                          NCollection_Array1<gp_Pnt>&        Poles,
                          NCollection_Array1<gp_Vec>&        DPoles,
                          NCollection_Array1<double>&        Weights,
                          NCollection_Array1<double>&        DWeights)
{
  if (Family.IsCircle())
    return GeomFill::GetCircle(TConv,
                               ns1,
                               ns2,
                               dn1w,
                               dn2w,
                               nplan,
                               dnplan,
                               pts1,
                               pts2,
                               tang1,
                               tang2,
                               Rayon,
                               DRayon,
                               Center,
                               DCenter,
                               Poles,
                               DPoles,
                               Weights,
                               DWeights);
  NCollection_Array1<gp_Pnt> q(1, 3);
  NCollection_Array1<gp_Vec> dq(1, 3);
  NCollection_Array1<double> qw(1, 3);
  NCollection_Array1<double> dqw(1, 3);
  const bool                 done = GeomFill::GetCircle(Convert_TgtThetaOver2_1,
                                                        ns1,
                                                        ns2,
                                                        dn1w,
                                                        dn2w,
                                                        nplan,
                                                        dnplan,
                                                        pts1,
                                                        pts2,
                                                        tang1,
                                                        tang2,
                                                        Rayon,
                                                        DRayon,
                                                        Center,
                                                        DCenter,
                                                        q,
                                                        dq,
                                                        qw,
                                                        dqw);
  FamilySection(Family,
                CircleSpanOf(q, qw, &dq, &dqw, nullptr, nullptr),
                Poles,
                Weights,
                &DPoles,
                &DWeights,
                nullptr,
                nullptr);
  return done;
}

//=================================================================================================

bool BlendFunc::SectionOf(const BlendFunc_SectionFamily&     Family,
                          const Convert_ParameterisationType TConv,
                          const gp_Vec&                      ns1,
                          const gp_Vec&                      ns2,
                          const gp_Vec&                      dn1w,
                          const gp_Vec&                      dn2w,
                          const gp_Vec&                      d2n1w,
                          const gp_Vec&                      d2n2w,
                          const gp_Vec&                      nplan,
                          const gp_Vec&                      dnplan,
                          const gp_Vec&                      d2nplan,
                          const gp_Pnt&                      pts1,
                          const gp_Pnt&                      pts2,
                          const gp_Vec&                      tang1,
                          const gp_Vec&                      tang2,
                          const gp_Vec&                      Dtang1,
                          const gp_Vec&                      Dtang2,
                          const double                       Rayon,
                          const double                       DRayon,
                          const double                       D2Rayon,
                          const gp_Pnt&                      Center,
                          const gp_Vec&                      DCenter,
                          const gp_Vec&                      D2Center,
                          NCollection_Array1<gp_Pnt>&        Poles,
                          NCollection_Array1<gp_Vec>&        DPoles,
                          NCollection_Array1<gp_Vec>&        D2Poles,
                          NCollection_Array1<double>&        Weights,
                          NCollection_Array1<double>&        DWeights,
                          NCollection_Array1<double>&        D2Weights)
{
  if (Family.IsCircle())
    return GeomFill::GetCircle(TConv,
                               ns1,
                               ns2,
                               dn1w,
                               dn2w,
                               d2n1w,
                               d2n2w,
                               nplan,
                               dnplan,
                               d2nplan,
                               pts1,
                               pts2,
                               tang1,
                               tang2,
                               Dtang1,
                               Dtang2,
                               Rayon,
                               DRayon,
                               D2Rayon,
                               Center,
                               DCenter,
                               D2Center,
                               Poles,
                               DPoles,
                               D2Poles,
                               Weights,
                               DWeights,
                               D2Weights);
  NCollection_Array1<gp_Pnt> q(1, 3);
  NCollection_Array1<gp_Vec> dq(1, 3);
  NCollection_Array1<gp_Vec> d2q(1, 3);
  NCollection_Array1<double> qw(1, 3);
  NCollection_Array1<double> dqw(1, 3);
  NCollection_Array1<double> d2qw(1, 3);
  const bool                 done = GeomFill::GetCircle(Convert_TgtThetaOver2_1,
                                                        ns1,
                                                        ns2,
                                                        dn1w,
                                                        dn2w,
                                                        d2n1w,
                                                        d2n2w,
                                                        nplan,
                                                        dnplan,
                                                        d2nplan,
                                                        pts1,
                                                        pts2,
                                                        tang1,
                                                        tang2,
                                                        Dtang1,
                                                        Dtang2,
                                                        Rayon,
                                                        DRayon,
                                                        D2Rayon,
                                                        Center,
                                                        DCenter,
                                                        D2Center,
                                                        q,
                                                        dq,
                                                        d2q,
                                                        qw,
                                                        dqw,
                                                        d2qw);
  FamilySection(Family,
                CircleSpanOf(q, qw, &dq, &dqw, &d2q, &d2qw),
                Poles,
                Weights,
                &DPoles,
                &DWeights,
                &D2Poles,
                &D2Weights);
  return done;
}

//=================================================================================================

GeomAbs_Shape BlendFunc::NextShape(const GeomAbs_Shape S)
{
  switch (S)
  {
    case GeomAbs_C0:
      return GeomAbs_C1;
    case GeomAbs_C1:
      return GeomAbs_C2;
    case GeomAbs_C2:
      return GeomAbs_C3;
    default:
      break;
  }
  return GeomAbs_CN;
}

//=================================================================================================

bool BlendFunc::ComputeNormal(const occ::handle<Adaptor3d_Surface>& Surf,
                              const gp_Pnt2d&                       p2d,
                              gp_Vec&                               Normal)
{
  const int    MaxOrder = 3;
  const double U        = p2d.X();
  const double V        = p2d.Y();

  int i, j;

  NCollection_Array2<gp_Vec> DerSurf(0, MaxOrder + 1, 0, MaxOrder + 1);
  for (i = 1; i <= MaxOrder + 1; i++)
  {
    DerSurf.SetValue(i, 0, Surf->DN(U, V, i, 0));
  }
  for (i = 0; i <= MaxOrder + 1; i++)
  {
    for (j = 1; j <= MaxOrder + 1; j++)
    {
      DerSurf.SetValue(i, j, Surf->DN(U, V, i, j));
    }
  }

  NCollection_Array2<gp_Vec> DerNUV(0, MaxOrder, 0, MaxOrder);
  for (i = 0; i <= MaxOrder; i++)
  {
    for (j = 0; j <= MaxOrder; j++)
    {
      DerNUV.SetValue(i, j, CSLib::DNNUV(i, j, DerSurf));
    }
  }

  gp_Dir             thenormal;
  CSLib_NormalStatus stat;
  int                OrderU, OrderV;
  const double       Umin = Surf->FirstUParameter();
  const double       Umax = Surf->LastUParameter();
  const double       Vmin = Surf->FirstVParameter();
  const double       Vmax = Surf->LastVParameter(); // szv: was FirstVParameter!
  CSLib::Normal(MaxOrder,
                DerNUV,
                double(1.e-9),
                U,
                V,
                Umin,
                Umax,
                Vmin,
                Vmax,
                stat,
                thenormal,
                OrderU,
                OrderV);
  if (stat == CSLib_Defined)
  {
    Normal.SetXYZ(thenormal.XYZ());
    return true;
  }
  return false;
}

//=================================================================================================

bool BlendFunc::ComputeDNormal(const occ::handle<Adaptor3d_Surface>& Surf,
                               const gp_Pnt2d&                       p2d,
                               gp_Vec&                               Normal,
                               gp_Vec&                               DNu,
                               gp_Vec&                               DNv)
{
  const int    MaxOrder = 3;
  const double U        = p2d.X();
  const double V        = p2d.Y();

  int i, j;

  NCollection_Array2<gp_Vec> DerSurf(0, MaxOrder + 1, 0, MaxOrder + 1);
  for (i = 1; i <= MaxOrder + 1; i++)
  {
    DerSurf.SetValue(i, 0, Surf->DN(U, V, i, 0));
  }
  for (i = 0; i <= MaxOrder + 1; i++)
  {
    for (j = 1; j <= MaxOrder + 1; j++)
    {
      DerSurf.SetValue(i, j, Surf->DN(U, V, i, j));
    }
  }

  NCollection_Array2<gp_Vec> DerNUV(0, MaxOrder, 0, MaxOrder);
  for (i = 0; i <= MaxOrder; i++)
  {
    for (j = 0; j <= MaxOrder; j++)
    {
      DerNUV.SetValue(i, j, CSLib::DNNUV(i, j, DerSurf));
    }
  }

  gp_Dir             thenormal;
  CSLib_NormalStatus stat;
  int                OrderU, OrderV;
  const double       Umin = Surf->FirstUParameter();
  const double       Umax = Surf->LastUParameter();
  const double       Vmin = Surf->FirstVParameter();
  const double       Vmax = Surf->LastVParameter(); // szv: was FirstVParameter!
  CSLib::Normal(MaxOrder,
                DerNUV,
                double(1.e-9),
                U,
                V,
                Umin,
                Umax,
                Vmin,
                Vmax,
                stat,
                thenormal,
                OrderU,
                OrderV);
  if (stat == CSLib_Defined)
  {
    Normal.SetXYZ(thenormal.XYZ());
    DNu = CSLib::DNNormal(1, 0, DerNUV, OrderU, OrderV);
    DNv = CSLib::DNNormal(0, 1, DerNUV, OrderU, OrderV);
    return true;
  }
  return false;
}
