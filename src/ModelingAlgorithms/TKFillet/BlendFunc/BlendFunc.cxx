#include <Standard_Failure.hxx>
#include <optional>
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

#include <vector>
#include <Standard_ConstructionError.hxx>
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

//! A value along the spine with its first and second derivatives.
struct Jet
{
  double V = 0.0, D = 0.0, DD = 0.0;
};

Jet operator+(const Jet& a, const Jet& b)
{
  return {a.V + b.V, a.D + b.D, a.DD + b.DD};
}

Jet operator-(const Jet& a, const Jet& b)
{
  return {a.V - b.V, a.D - b.D, a.DD - b.DD};
}

Jet operator*(const Jet& a, const Jet& b)
{
  return {a.V * b.V, a.D * b.V + a.V * b.D, a.DD * b.V + 2.0 * a.D * b.D + a.V * b.DD};
}

Jet operator*(const double k, const Jet& a)
{
  return {k * a.V, k * a.D, k * a.DD};
}

Jet Inverse(const Jet& a)
{
  const double i = 1.0 / a.V;
  return {i, -a.D * i * i, (2.0 * a.D * a.D * i - a.DD) * i * i};
}

Jet operator/(const Jet& a, const Jet& b)
{
  return a * Inverse(b);
}

Jet Sqrt(const Jet& a)
{
  const double r = std::sqrt(a.V);
  const double d = 0.5 * a.D / r;
  return {r, d, (0.5 * a.DD - d * d) / r};
}

//! A vector along the spine with its first and second derivatives.
struct VJet
{
  gp_XYZ V, D, DD;
};

VJet operator+(const VJet& a, const VJet& b)
{
  return {a.V + b.V, a.D + b.D, a.DD + b.DD};
}

VJet operator-(const VJet& a, const VJet& b)
{
  return {a.V - b.V, a.D - b.D, a.DD - b.DD};
}

VJet operator*(const Jet& k, const VJet& a)
{
  return {k.V * a.V, k.D * a.V + k.V * a.D, k.DD * a.V + 2.0 * k.D * a.D + k.V * a.DD};
}

Jet Dot(const VJet& a, const VJet& b)
{
  return {a.V.Dot(b.V),
          a.D.Dot(b.V) + a.V.Dot(b.D),
          a.DD.Dot(b.V) + 2.0 * a.D.Dot(b.D) + a.V.Dot(b.DD)};
}

VJet Cross(const VJet& a, const VJet& b)
{
  return {a.V.Crossed(b.V),
          a.D.Crossed(b.V) + a.V.Crossed(b.D),
          a.DD.Crossed(b.V) + 2.0 * a.D.Crossed(b.D) + a.V.Crossed(b.DD)};
}

VJet Unit(const VJet& a)
{
  return Inverse(Sqrt(Dot(a, a))) * a;
}

//! The pole `i` of an arc as a jet.
VJet PoleJet(const BlendFunc_CircleSpan& Arc, const int i)
{
  return {Arc.Poles[i].XYZ(), Arc.DPoles[i].XYZ(), Arc.D2Poles[i].XYZ()};
}

//! The derivative of the order (Nu, Nv) of a surface, the third and fourth through DN.
gp_XYZ SurfaceDerivative(const Adaptor3d_Surface& S,
                         const double             U,
                         const double             V,
                         const int                Nu,
                         const int                Nv)
{
  return S.DN(U, V, Nu, Nv).XYZ();
}

//! The derivative (Nu, Nv) of the face along the spine, the contact moving at (DU, DV), (D2U, D2V).
VJet SurfaceJet(const BlendFunc_SectionContact& C, const int Nu, const int Nv, const int Order)
{
  const Adaptor3d_Surface& S = *C.Surface;
  VJet                     j;
  j.V = SurfaceDerivative(S, C.U, C.V, Nu, Nv);
  if (Order >= 1)
  {
    const gp_XYZ su = SurfaceDerivative(S, C.U, C.V, Nu + 1, Nv);
    const gp_XYZ sv = SurfaceDerivative(S, C.U, C.V, Nu, Nv + 1);
    j.D             = C.DU * su + C.DV * sv;
    if (Order >= 2)
      j.DD = C.DU * C.DU * SurfaceDerivative(S, C.U, C.V, Nu + 2, Nv)
             + 2.0 * C.DU * C.DV * SurfaceDerivative(S, C.U, C.V, Nu + 1, Nv + 1)
             + C.DV * C.DV * SurfaceDerivative(S, C.U, C.V, Nu, Nv + 2) + C.D2U * su + C.D2V * sv;
  }
  return j;
}

//! The curvature the section must have at the contact `C` to bend as its face does across the line
//! of contact: the normal curvature of the face in the direction `Tangent` of the section, positive
//! when the face bends toward `Inward` (the side of the section's chord), divided by the cosine of
//! the angle between the face normal and `Inward` (Meusnier: the section plane holds the tangent
//! but not always the face normal). No face, no bend.
Jet ContactCurvature(const BlendFunc_SectionContact& C,
                     const VJet&                     Tangent,
                     const VJet&                     Inward,
                     const int                       Order)
{
  if (C.Surface == nullptr)
    return Jet();
  const VJet su  = SurfaceJet(C, 1, 0, Order);
  const VJet sv  = SurfaceJet(C, 0, 1, Order);
  const VJet suu = SurfaceJet(C, 2, 0, Order);
  const VJet suv = SurfaceJet(C, 1, 1, Order);
  const VJet svv = SurfaceJet(C, 0, 2, Order);
  VJet       n   = Unit(Cross(su, sv));
  Jet        cs  = Dot(n, Inward);
  if (cs.V < 0.0)
  {
    n  = Jet{-1.0, 0.0, 0.0} * n;
    cs = -1.0 * cs;
  }
  // the tangent in the face's parameters: t = a Su + b Sv (least squares, t lies in the tangent
  // plane)
  const Jet e   = Dot(su, su);
  const Jet f   = Dot(su, sv);
  const Jet g   = Dot(sv, sv);
  const Jet tu  = Dot(Tangent, su);
  const Jet tv  = Dot(Tangent, sv);
  const Jet det = e * g - f * f;
  // a point where the face's parameters degenerate (the pole of a ball, the apex of a cone) or the face turns edge-on
  // to the section has no curvature across the line of contact to read: the section is not bent there
  if (det.V <= Precision::SquareConfusion() || cs.V <= Precision::Angular())
  {
    return Jet{0.0, 0.0, 0.0};
  }
  const Jet a   = (g * tu - f * tv) / det;
  const Jet b   = (e * tv - f * tu) / det;
  const Jet two{2.0, 0.0, 0.0};
  const Jet second = a * a * Dot(suu, n) + two * a * b * Dot(suv, n) + b * b * Dot(svv, n);
  const Jet first  = a * a * e + two * a * b * f + b * b * g;
  if (first.V <= Precision::SquareConfusion())
  {
    return Jet{0.0, 0.0, 0.0};
  }
  return second / (first * cs);
}

//! Whether the section of Family is laid as a conic on the three poles of the arc: a conic of a
//! shoulder, or the arc of a fillet of two legs stretched to them.
bool OfThreePoles(const BlendFunc_SectionFamily& Family)
{
  return Family.Kind != BlendFunc_CurvatureContinuousSection;
}
} // namespace

void BlendFunc::FamilyShape(const BlendFunc_SectionFamily& Family,
                            int&                           NbPoles,
                            int&                           NbKnots,
                            int&                           Degree,
                            Convert_ParameterisationType&  TypeConv)
{
  NbPoles  = OfThreePoles(Family) ? 3 : 5;
  NbKnots  = 2;
  Degree   = NbPoles - 1;
  TypeConv = Convert_TgtThetaOver2_1;
}

//=================================================================================================

void BlendFunc::FamilyMults(const BlendFunc_SectionFamily& Family, NCollection_Array1<int>& TMults)
{
  const int ends         = OfThreePoles(Family) ? 3 : 5;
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
  else if (Family.Kind == BlendFunc_CircleSection)
    Weights(Weights.Lower() + 1) = std::cos(0.5 * AngleMax);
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

//! The slant of the second face to the tangent of the first below which a fillet of two legs has
//! no meeting of the tangents and is laid on its chord: 1e-6 rad, a meeting 1e6 legs away - the
//! angular tolerance of the kernel (1e-12) would send it 1e12 legs away first.
static constexpr double THE_LEGS_SLANT = 1.0e-6;

BlendFunc_CircleSpan BlendFunc::LegsSpanOf(const BlendFunc_LegsContacts& C)
{
  const int  order = C.Order >= 1 ? 1 : 0;
  const auto jet   = [order](const gp_XYZ& V, const gp_XYZ& D) {
    return VJet{V, order >= 1 ? D : gp_XYZ(), gp_XYZ()};
  };
  const VJet p1 = jet(C.P1.XYZ(), C.DP1.XYZ());
  const VJet p2 = jet(C.P2.XYZ(), C.DP2.XYZ());
  const VJet n1 = jet(C.N1.XYZ(), C.DN1.XYZ());
  const VJet n2 = jet(C.N2.XYZ(), C.DN2.XYZ());
  const VJet np = jet(C.Plane.XYZ(), C.DPlane.XYZ());
  // the tangent of the first face in the plane of the section, and how slanted the second face is
  // to it
  const VJet           u1    = Cross(np, n1);
  const Jet            slant = Dot(u1, n2);
  BlendFunc_CircleSpan arc;
  arc.Order = order;
  VJet t    = Jet{0.5, 0.0, 0.0} * (p1 + p2);
  Jet  w{1.0, 0.0, 0.0};
  // faces meeting tangent (or a face of no normal) have no meeting of their tangents: the section
  // is the chord, weight 1
  if (std::abs(slant.V) >= THE_LEGS_SLANT)
  {
    t             = p1 + (Dot(p2 - p1, n2) / slant) * u1;
    const VJet a  = t - p1;
    const VJet b  = p2 - t;
    const Jet  aa = Dot(a, a);
    const Jet  bb = Dot(b, b);
    // the arc turns its tangent by the angle between a and b; the weight of its one span is the
    // cosine of half of it, sqrt((1 + cos) / 2)
    if (aa.V > Precision::SquareConfusion() && bb.V > Precision::SquareConfusion())
    {
      const Jet cosine = Dot(a, b) / Sqrt(aa * bb);
      const Jet square = 0.5 * (Jet{1.0, 0.0, 0.0} + cosine);
      // a turn of nearly pi (faces meeting at a knife edge) leaves a weight of nearly nought, whose
      // root has no derivative there: held at its value
      w = square.V > THE_LEGS_SLANT * THE_LEGS_SLANT
            ? Sqrt(square)
            : Jet{std::sqrt(std::max(square.V, 0.0)), 0.0, 0.0};
    }
  }
  const VJet poles[3] = {p1, t, p2};
  for (int i = 0; i < 3; i++)
  {
    arc.Poles[i]  = gp_Pnt(poles[i].V);
    arc.DPoles[i] = gp_Vec(poles[i].D);
  }
  arc.Weight  = w.V;
  arc.DWeight = w.D;
  return arc;
}

//=================================================================================================

void BlendFunc::FamilySection(const BlendFunc_SectionFamily&   Family,
                              const BlendFunc_CircleSpan&      Arc,
                              NCollection_Array1<gp_Pnt>&      Poles,
                              NCollection_Array1<double>&      Weights,
                              NCollection_Array1<gp_Vec>*      DPoles,
                              NCollection_Array1<double>*      DWeights,
                              NCollection_Array1<gp_Vec>*      D2Poles,
                              NCollection_Array1<double>*      D2Weights,
                              const BlendFunc_SectionContacts* Contacts)
{
  const int  l      = Poles.Lower();
  const bool first  = Arc.Order >= 1 && DPoles != nullptr && DWeights != nullptr;
  const bool second = Arc.Order >= 2 && D2Poles != nullptr && D2Weights != nullptr;
  if (OfThreePoles(Family))
  {
    // a conic holds its shoulder all along; the arc of two legs (the circle reaches here only for
    // them) keeps the weight of the arc, which runs with the angle between the faces
    const bool   conic = Family.Kind == BlendFunc_ConicSection;
    const double w     = conic ? Family.Rho / (1.0 - Family.Rho) : Arc.Weight;
    for (int i = 0; i < 3; i++)
    {
      Poles(l + i)   = Arc.Poles[i];
      Weights(l + i) = i == 1 ? w : 1.0;
      if (first)
      {
        (*DPoles)(l + i)   = Arc.DPoles[i];
        (*DWeights)(l + i) = i == 1 && !conic ? Arc.DWeight : 0.0;
      }
      if (second)
      {
        (*D2Poles)(l + i)   = Arc.D2Poles[i];
        (*D2Weights)(l + i) = i == 1 && !conic ? Arc.D2Weight : 0.0;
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
  // past about 164 deg at a leg of 0.15 the middle weight is no weight: such a section is not laid
  if (!(Weights(l + 2) > 0.0))
  {
    throw Standard_ConstructionError("BlendFunc::FamilySection: the arc opens past what a curvature-continuous section of this leg holds");
  }
  // the middle pole off the meeting of the tangents, so the section bends at each contact point as
  // its face does across the line of contact: the curvature of the rational quartic (weights 1, 1,
  // wq, 1, 1) at its first pole is (3/4) wq h / (a L)^2, h the distance of the middle pole from the
  // first tangent, L the length of that tangent to its meeting; the middle pole stands where the
  // two tangent lines, each moved inward by its h, meet.
  VJet bend;
  bool bent = false;
  // a section shrunk to a point (the faces meet tangent, the stripe runs out) has no tangents to
  // bend along; its bend goes to zero with the square of its size
  const bool sized = Arc.Poles[0].Distance(Arc.Poles[1]) > Precision::Confusion()
                     && Arc.Poles[2].Distance(Arc.Poles[1]) > Precision::Confusion();
  if (sized && Contacts != nullptr
      && (Contacts->First.Surface != nullptr || Contacts->Last.Surface != nullptr))
  {
    const int  order = second ? 2 : (first ? 1 : 0);
    const VJet p0    = PoleJet(Arc, 0);
    const VJet pa    = PoleJet(Arc, 1);
    const VJet p2    = PoleJet(Arc, 2);
    const VJet t1    = pa - p0;
    const VJet t2    = pa - p2;
    const VJet u1    = Unit(t1);
    const VJet u2    = Unit(t2);
    const VJet c1    = p2 - p0;
    const VJet c2    = p0 - p2;
    const VJet m1    = Unit(c1 - Dot(c1, u1) * u1);
    const VJet m2    = Unit(c2 - Dot(c2, u2) * u2);
    const Jet  k1    = ContactCurvature(Contacts->First, u1, m1, order);
    const Jet  k2    = ContactCurvature(Contacts->Last, u2, m2, order);
    const Jet  wq    = Jet{1.0, 0.0, 0.0}
                       * Jet{QuarticWeight(a, Arc.Weight),
                             QuarticSlope(a) * Arc.DWeight,
                             QuarticSlope(a) * Arc.D2Weight};
    const Jet  lever{4.0 / 3.0 * a * a, 0.0, 0.0};
    const Jet  h1 = lever * k1 * Dot(t1, t1) / wq;
    const Jet  h2 = lever * k2 * Dot(t2, t2) / wq;
    const Jet  c  = Dot(m1, m2);
    const Jet  sn = Jet{1.0, 0.0, 0.0} - c * c;
    // the two moved tangent lines parallel (the faces nearly tangent) meet nowhere: the section is not bent
    if (sn.V > Precision::Angular())
    {
      bend = ((h1 - c * h2) / sn) * m1 + ((h2 - c * h1) / sn) * m2;
      bent = true;
      Poles(l + 2).ChangeCoord() += bend.V;
    }
  }
  if (first)
  {
    (*DPoles)(l)     = Arc.DPoles[0];
    (*DPoles)(l + 1) = BetweenD(Arc.DPoles[0], Arc.DPoles[1], a);
    (*DPoles)(l + 2) = Arc.DPoles[1];
    if (bent)
      (*DPoles)(l + 2) += gp_Vec(bend.D);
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
    if (bent)
      (*D2Poles)(l + 2) += gp_Vec(bend.DD);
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
                          NCollection_Array1<double>&        Weights,
                          const BlendFunc_SectionContacts*   Contacts)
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
                nullptr,
                Contacts);
}

//=================================================================================================

namespace
{
//! The farthest a family is carried past its ends to reach an edge, as a share of its arc: on the
//! ball R10 on a plate and the bosses of a plate rounded R2 the points of the edges lie within 0.14 of
//! the arc past the contacts laid; a share past a whole arc is no section of this family.
constexpr double MOST_SHARE = 1.0;

//! A pole of a rational curve in homogeneous coordinates: the point times its weight, and the weight.
struct Homogeneous
{
  gp_XYZ Xw;
  double W = 1.0;
};

//! The point of the rational Bezier `H` at `t` and its first derivative, by de Casteljau.
void RationalPoint(const std::vector<Homogeneous>& H, const double t, gp_Pnt& P, gp_Vec& D)
{
  std::vector<Homogeneous> b = H;
  const int                n = static_cast<int>(b.size()) - 1;
  for (int r = 1; r < n; r++)
  {
    for (int i = 0; i + r <= n; i++)
    {
      b[i].Xw = b[i].Xw * (1.0 - t) + b[i + 1].Xw * t;
      b[i].W  = b[i].W * (1.0 - t) + b[i + 1].W * t;
    }
  }
  // the last two points of the triangle: their blend is the point, their difference the derivative
  const gp_XYZ X  = b[0].Xw * (1.0 - t) + b[1].Xw * t;
  const double W  = b[0].W * (1.0 - t) + b[1].W * t;
  const gp_XYZ DX = (b[1].Xw - b[0].Xw) * n;
  const double DW = (b[1].W - b[0].W) * n;
  P.SetXYZ(X / W);
  D.SetXYZ((DX - P.XYZ() * DW) / W);
}

//! The share of the rational Bezier `H` where it passes nearest `Target`, from the guess `t`: out of
//! [0, 1] where the target lies past an end of the curve, the curve carried on beyond it; none where
//! the search does not settle within the range.
std::optional<double> NearestShare(const std::vector<Homogeneous>& H, const gp_Pnt& Target, double t)
{
  // Newton on (C(t) - Target).C'(t), its derivative taken as |C'(t)|^2: the curve is near the target there
  for (int k = 0; k < 30; k++)
  {
    gp_Pnt P;
    gp_Vec D;
    RationalPoint(H, t, P, D);
    const double slope = D.SquareMagnitude();
    if (slope <= gp::Resolution())
    {
      return std::nullopt;
    }
    const double step = gp_Vec(Target, P).Dot(D) / slope;
    const double next = t - step;
    if (next < -MOST_SHARE || next > 1.0 + MOST_SHARE)
    {
      return std::nullopt;
    }
    t = next;
    if (std::abs(step) < 1.e-14)
    {
      return t;
    }
  }
  return std::nullopt;
}
//! The part of the rational Bezier `H` up to the share `t`, by de Casteljau: the first column of the
//! triangle (carried past the end where t is past 1).
std::vector<Homogeneous> LeftPart(std::vector<Homogeneous> b, const double t)
{
  const int                n = static_cast<int>(b.size()) - 1;
  std::vector<Homogeneous> left(n + 1);
  left[0] = b[0];
  for (int r = 1; r <= n; r++)
  {
    for (int i = 0; i + r <= n; i++)
    {
      b[i].Xw = b[i].Xw * (1.0 - t) + b[i + 1].Xw * t;
      b[i].W  = b[i].W * (1.0 - t) + b[i + 1].W * t;
    }
    left[r] = b[0];
  }
  return left;
}

//! The part of the rational Bezier `H` from the share `t`, by de Casteljau: the last diagonal of the
//! triangle (carried before the start where t is below 0).
std::vector<Homogeneous> RightPart(std::vector<Homogeneous> b, const double t)
{
  const int                n = static_cast<int>(b.size()) - 1;
  std::vector<Homogeneous> right(n + 1);
  right[n] = b[n];
  for (int r = 1; r <= n; r++)
  {
    for (int i = 0; i + r <= n; i++)
    {
      b[i].Xw = b[i].Xw * (1.0 - t) + b[i + 1].Xw * t;
      b[i].W  = b[i].W * (1.0 - t) + b[i + 1].W * t;
    }
    right[n - r] = b[n - r];
  }
  return right;
}
} // namespace

void BlendFunc::RestrictedSectionOf(const BlendFunc_SectionFamily&     Family,
                                    const Convert_ParameterisationType TConv,
                                    const BlendFunc_SectionEnds&       Ends,
                                    const gp_Vec&                      nplan,
                                    const double                       Rayon,
                                    const gp_Pnt&                      Center,
                                    NCollection_Array1<gp_Pnt>&        Poles,
                                    NCollection_Array1<double>&        Weights,
                                    const BlendFunc_SectionContacts*   Contacts)
{
  const gp_Vec ns1 = gp_Vec(Center, Ends.First).Normalized();
  const gp_Vec ns2 = gp_Vec(Center, Ends.Last).Normalized();
  // the direction of an end of the arc laid: the reference face's normal taken away from the centre, the end itself
  // where it has none
  const auto laid = [&](const gp_Vec& reference, const gp_Vec& end) {
    const double len = reference.Magnitude();
    if (len <= gp::Resolution())
    {
      return end;
    }
    gp_Vec n = reference / len;
    return n.Dot(end) < 0.0 ? n.Reversed() : n;
  };
  const gp_Vec nv1   = laid(Ends.FirstReference, ns1);
  const gp_Vec nv2   = laid(Ends.LastReference, ns2);
  const double arc   = nv1.Angle(nv2);
  const bool   onEdge = Ends.FirstReference.Magnitude() > gp::Resolution() || Ends.LastReference.Magnitude() > gp::Resolution();
  // the circle, no end on an edge, or an arc laid that does not open: the arc between the ends themselves
  if (Family.IsCircle() || !onEdge || !(arc > Precision::Angular()))
  {
    SectionOf(Family, TConv, ns1, ns2, nplan, Ends.First, Ends.Last, Rayon, Center, Poles, Weights, Contacts);
    return;
  }
  // the arc between the ends themselves: where the arc laid opens past half a turn, the family will not lay it, or
  // the cut is no piece of it
  const auto arcItself = [&]() {
    SectionOf(Family, TConv, ns1, ns2, nplan, Ends.First, Ends.Last, Rayon, Center, Poles, Weights, Contacts);
  };
  if (!(arc < M_PI - Precision::Angular()))
  {
    arcItself();
    return;
  }
  const gp_Pnt pv1 = Center.Translated(nv1 * Rayon);
  const gp_Pnt pv2 = Center.Translated(nv2 * Rayon);
  try
  {
    SectionOf(Family, TConv, nv1, nv2, nplan, pv1, pv2, Rayon, Center, Poles, Weights, Contacts);
  }
  catch (const Standard_Failure&)
  {
    arcItself();
    return;
  }
  const int                l = Poles.Lower();
  const int                n = Poles.Upper() - l;
  std::vector<Homogeneous> H(n + 1);
  for (int i = 0; i <= n; i++)
  {
    H[i] = Homogeneous{Poles(l + i).XYZ() * Weights(l + i), Weights(l + i)};
  }
  // the shares where the family passes nearest each end on an edge, guessed by the turn from the first end laid to
  // the end, against the turn of the arc laid
  const gp_Vec axis  = nv1.Crossed(nv2).Normalized();
  const auto   share = [&](const gp_Vec& end) {
    return std::atan2(nv1.Crossed(end).Dot(axis), nv1.Dot(end)) / arc;
  };
  const std::optional<double> t1 =
    Ends.FirstReference.Magnitude() > gp::Resolution() ? NearestShare(H, Ends.First, share(ns1)) : 0.0;
  const std::optional<double> t2 =
    Ends.LastReference.Magnitude() > gp::Resolution() ? NearestShare(H, Ends.Last, share(ns2)) : 1.0;
  if (!t1 || !t2 || !(*t2 > *t1 + Precision::Confusion()) || !(std::abs(*t2) > Precision::Confusion()))
  {
    arcItself();
    return;
  }
  // the part [t1, t2], by de Casteljau: the part up to t2, then of it the part from t1 / t2
  std::vector<Homogeneous> part = LeftPart(H, *t2);
  if (*t1 != 0.0)
  {
    part = RightPart(part, *t1 / *t2);
  }
  for (const Homogeneous& pole : part)
  {
    if (!(pole.W > 0.0))
    {
      arcItself();
      return;
    }
  }
  // the end weights brought back to one, the shape kept: w_i a^(n-i) b^i, a = w_0^(-1/n), b = w_n^(-1/n)
  const double a  = std::pow(part[0].W, -1.0 / n);
  const double bb = std::pow(part[n].W, -1.0 / n);
  for (int i = 0; i <= n; i++)
  {
    Poles(l + i).SetXYZ(part[i].Xw / part[i].W);
    Weights(l + i) = part[i].W * std::pow(a, n - i) * std::pow(bb, i);
  }
  Weights(l)     = 1.0;
  Weights(l + n) = 1.0;
  // each end put on its point, its tangent keeping its direction: the end pole alone moved by the 0.13 mm a conic of
  // 0.7 passes from the edge of a cut boss turned its tangent some degrees and the stripe folded over. A pole of its
  // own beside each end goes with it; the one middle pole of a conic goes to where the two tangents, through the ends
  // moved, meet (moved with the last end only, the first tangent turned 5.2 deg off the ball it touches). At the joint
  // onto the edge the shift is nought
  const gp_Vec toFirst(Poles(l), Ends.First);
  const gp_Vec toLast(Poles(l + n), Ends.Last);
  if (n == 2)
  {
    const gp_Vec d0(Poles(l), Poles(l + 1));
    const gp_Vec d2(Poles(l + 2), Poles(l + 1));
    const gp_Vec N      = nplan.Normalized();
    const double across = d0.Crossed(d2).Dot(N);
    if (std::abs(across) > Precision::Angular() * d0.Magnitude() * d2.Magnitude())
    {
      const double s0 = gp_Vec(Ends.First, Ends.Last).Crossed(d2).Dot(N) / across;
      Poles(l + 1)    = Ends.First.Translated(d0 * s0);
    }
  }
  else
  {
    Poles(l + 1).Translate(toFirst);
    Poles(l + n - 1).Translate(toLast);
  }
  Poles(l)     = Ends.First;
  Poles(l + n) = Ends.Last;
}

//=================================================================================================

gp_Vec BlendFunc::NormalInPlane(const gp_Vec& Normal, const gp_Vec& Spine)
{
  const double len = Spine.Crossed(Normal).Magnitude();
  if (len <= gp::Resolution())
  {
    return gp_Vec(0.0, 0.0, 0.0);
  }
  gp_Vec inPlane;
  inPlane.SetLinearForm(Spine.Dot(Normal) / len, Spine, -1. / len, Normal);
  return inPlane;
}

//=================================================================================================

void BlendFunc::RestrictedSectionAt(const BlendFunc_SectionFamily&     Family,
                                    const Convert_ParameterisationType TConv,
                                    const BlendFunc_RestrictedState&   State,
                                    NCollection_Array1<gp_Pnt>&        Poles,
                                    NCollection_Array1<double>&        Weights)
{
  gp_Pnt onFace;
  gp_Vec d1u, d1v;
  State.Surface->D1(State.U, State.V, onFace, d1u, d1v);
  const gp_Vec spine = State.Spine.Normalized();
  // the normal of the face in the plane of the section, the centre a radius along it
  const gp_Vec ns = NormalInPlane(d1u.Crossed(d1v), spine);
  const gp_Pnt center(onFace.XYZ() + State.Radius * ns.XYZ());
  const gp_Vec plane = State.Turned ? spine.Reversed() : spine;
  // the reference face at the point of the edge: its normal in the plane of the section
  gp_Vec                    nref(0.0, 0.0, 0.0);
  BlendFunc_SectionContacts contacts;
  contacts.First = {State.Surface, State.U, State.V, 0.0, 0.0, 0.0, 0.0};
  if (State.Reference != nullptr)
  {
    gp_Pnt onRef;
    gp_Vec du, dv;
    State.Reference->D1(State.RefU, State.RefV, onRef, du, dv);
    nref          = NormalInPlane(du.Crossed(dv), spine);
    contacts.Last = {State.Reference, State.RefU, State.RefV, 0.0, 0.0, 0.0, 0.0};
  }
  RestrictedSectionOf(Family,
                      TConv,
                      BlendFunc_SectionEnds{onFace, gp_Vec(0.0, 0.0, 0.0), State.OnEdge, nref},
                      plane,
                      std::abs(State.Radius),
                      center,
                      Poles,
                      Weights,
                      &contacts);
}

//=================================================================================================

void BlendFunc::DerivativesAcross(const NCollection_Array1<gp_Pnt>& Ahead,
                                  const NCollection_Array1<double>& AheadWeights,
                                  const NCollection_Array1<gp_Pnt>& Behind,
                                  const NCollection_Array1<double>& BehindWeights,
                                  const double                      Step,
                                  NCollection_Array1<gp_Vec>&       DPoles,
                                  NCollection_Array1<double>&       DWeights)
{
  for (int i = DPoles.Lower(); i <= DPoles.Upper(); i++)
  {
    DPoles(i)   = gp_Vec(Behind(i), Ahead(i)) / (2.0 * Step);
    DWeights(i) = (AheadWeights(i) - BehindWeights(i)) / (2.0 * Step);
  }
}

//=================================================================================================

void BlendFunc::RestrictedSectionD1(const BlendFunc_SectionFamily&     Family,
                                    const Convert_ParameterisationType TConv,
                                    const BlendFunc_RestrictedState&   At,
                                    const BlendFunc_RestrictedState&   Ahead,
                                    const BlendFunc_RestrictedState&   Behind,
                                    const double                       Step,
                                    NCollection_Array1<gp_Pnt>&        Poles,
                                    NCollection_Array1<gp_Vec>&        DPoles,
                                    NCollection_Array1<double>&        Weights,
                                    NCollection_Array1<double>&        DWeights)
{
  NCollection_Array1<gp_Pnt> ahead(Poles.Lower(), Poles.Upper());
  NCollection_Array1<gp_Pnt> behind(Poles.Lower(), Poles.Upper());
  NCollection_Array1<double> aheadW(Weights.Lower(), Weights.Upper());
  NCollection_Array1<double> behindW(Weights.Lower(), Weights.Upper());
  RestrictedSectionAt(Family, TConv, At, Poles, Weights);
  RestrictedSectionAt(Family, TConv, Ahead, ahead, aheadW);
  RestrictedSectionAt(Family, TConv, Behind, behind, behindW);
  DerivativesAcross(ahead, aheadW, behind, behindW, Step, DPoles, DWeights);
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
                          NCollection_Array1<double>&        DWeights,
                          const BlendFunc_SectionContacts*   Contacts)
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
                nullptr,
                Contacts);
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
                          NCollection_Array1<double>&        D2Weights,
                          const BlendFunc_SectionContacts*   Contacts)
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
                &D2Weights,
                Contacts);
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
