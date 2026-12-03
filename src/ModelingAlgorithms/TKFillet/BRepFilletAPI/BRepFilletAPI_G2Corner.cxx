// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#include <BRepFilletAPI_G2Corner.hxx>

#include <Adaptor3d_CurveOnSurface.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <BRepTools.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Builder.hxx>
#include <BRep_TEdge.hxx>
#include <BRep_TVertex.hxx>
#include <BRep_Tool.hxx>
#include <BSplCLib.hxx>
#include <GProp_GProps.hxx>
#include <BRepBndLib.hxx>
#include <Bnd_Box.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomLProp_SLProps.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <GeomPlate_BuildPlateSurface.hxx>
#include <GeomPlate_CurveConstraint.hxx>
#include <GeomPlate_Surface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom2dAPI_Interpolate.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Line.hxx>
#include <Precision.hxx>
#include <Standard_ErrorHandler.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Wire.hxx>
#include <math_Matrix.hxx>
#include <math_Vector.hxx>

#include <algorithm>
#include <cstddef>
#include <cmath>
#include <new>
#include <vector>

namespace
{
// The setting measured over twelve corners (g2 legs 0.15 and 0.3, R1.5 to 3, set back 0 and 3):
//! the plate on the contour: degree 4, order 2, 30 points a curve (20 and 45 are 3 to 10 times
//! worse, 60 and degree 5 diverge)
constexpr int THE_PLATE_DEGREE = 4;
constexpr int THE_PLATE_POINTS = 30;
//! a piece: degree 5, 8 uniform spans a direction and one more knot at a sixteenth from the vertex,
//! where the sections turn their curvature over 2 to 3.5 % of their length
constexpr int    THE_DEGREE = 5;
constexpr int    THE_SPANS  = 8;
constexpr double THE_KNOT   = 0.0625;
//! the stations an outer side and a seam are held at, and the samples of the plate inside a span
constexpr int THE_STATIONS     = 4 * (THE_DEGREE + THE_SPANS);
constexpr int THE_SPAN_SAMPLES = 4;
//! the weights of what a side holds (position, cross derivative, normal curvature) and of the seams
//! (position x 100, first x 10, second x 1); the poles no sample sees held by second differences
constexpr double THE_SIDE_WEIGHT   = 10.0;
constexpr double THE_SEAM_WEIGHT   = 1.0;
constexpr double THE_SMOOTH_WEIGHT = 1.0e-6;
//! near a vertex the cross data of the two sides meeting there do not agree above the first order:
//! the cross rows are left out over this share of a side next to it
constexpr double THE_CROSS_SKIP = 0.05;
//! the points of an arc length table of a border
constexpr int THE_ARC_STEPS = 4000;
//! the points a curve of a half border on a piece is laid through
constexpr int THE_PCURVE_POINTS = 33;
//! the largest tolerance an edge or a vertex of the pieces may be given, mm: the ceiling of a body
//! the program holds; a fit whose seams or borders stand apart by more is no lay (radii 2, 3, 1.5
//! on the three edges of a corner leave 2.4e-3). Where the walk itself leaves more at the corner,
//! that is the ceiling instead (set back 3, R2: edges 1.02e-3, vertices 2.56e-3; R3: 1.87e-3): the
//! borders the pieces share with the neighbours keep it
constexpr double THE_HELD_GAP = 1.0e-3;
//! how far a piece may stand off the face the walk filled the corner with, as a share of the
//! diagonal of that face's box: measured 0.094 mm on a box R2 (a share of 0.021), 0.186 on an L;
//! a pyramid's apex of four edges R1.5 stands 0.77 mm off (0.11), a dented wavy corner
constexpr double THE_FACE_SHARE = 0.06;
//! how much more a piece may bend than the faces around it at its borders: the pyramid's pieces
//! bend 4.97 mm^-1 against 0.72 of the stripes (6.9 times); the twelve corners of a box bend 1.15
//! to 2.18 times their stripes (R1.5 set back 3 the most)
constexpr double THE_BEND_RATIO = 3.0;
//! how far a piece may stand off the plate it is fitted to, mm (measured 2.2e-4 at most over twelve
//! corners): the pieces replace the face the blend filled the corner with, a G1 patch of another
//! shape (a corner of three roundings R2 of g2 sections: 0.297 mm^3 more under the pieces), so the
//! plate, not that face, is what they are held to
constexpr double THE_PLATE_GAP = 1.0e-3;
//! the samples a direction of a piece is checked against the plate at
constexpr int THE_PLATE_CHECKS = 16;

//! The value and the derivatives up to the second of a surface.
struct Jet
{
  gp_Pnt P;
  gp_Vec Su, Sv, Suu, Svv, Suv;
};

Jet JetOf(const occ::handle<Geom_Surface>& theSurface, const double theU, const double theV)
{
  Jet aJet;
  theSurface->D2(theU, theV, aJet.P, aJet.Su, aJet.Sv, aJet.Suu, aJet.Svv, aJet.Suv);
  return aJet;
}

//! The normal curvature of a surface along theDir (laid into its tangent plane), its normal turned
//! to theRef; false where the surface or the direction is singular.
bool NormalCurvature(const Jet& theJet, const gp_Vec& theDir, const gp_Vec& theRef, double& theK, gp_Vec& theN)
{
  gp_Vec aN = theJet.Su ^ theJet.Sv;
  if (aN.Magnitude() < 1.e-12)
  {
    return false;
  }
  aN.Normalize();
  if (aN.Dot(theRef) < 0.0)
  {
    aN.Reverse();
  }
  const double anE = theJet.Su.Dot(theJet.Su), aF = theJet.Su.Dot(theJet.Sv), aG = theJet.Sv.Dot(theJet.Sv);
  const double aDet = anE * aG - aF * aF;
  if (aDet < 1.e-24)
  {
    return false;
  }
  const double aB1 = theDir.Dot(theJet.Su), aB2 = theDir.Dot(theJet.Sv);
  const double anA = (aG * aB1 - aF * aB2) / aDet, aB = (anE * aB2 - aF * aB1) / aDet;
  const gp_Vec aT  = theJet.Su * anA + theJet.Sv * aB;
  const double aTT = aT.SquareMagnitude();
  if (aTT < 1.e-24)
  {
    return false;
  }
  theK = (theJet.Suu * (anA * anA) + theJet.Suv * (2.0 * anA * aB) + theJet.Svv * (aB * aB)).Dot(aN) / aTT;
  theN = aN;
  return true;
}

//! The larger of the two principal curvatures of a surface at (u, v), in size; 0 where it is not
//! defined there.
double BendAt(const occ::handle<Geom_Surface>& theSurface, const double theU, const double theV)
{
  GeomLProp_SLProps aProps(theSurface, theU, theV, 2, Precision::Confusion());
  if (!aProps.IsCurvatureDefined())
  {
    return 0.0;
  }
  return std::max(std::abs(aProps.MaxCurvature()), std::abs(aProps.MinCurvature()));
}

//! A border of the corner, run in the direction of its loop (sigma 0 -> 1, the share of its arc
//! length): its edge, the neighbour face, the curve on the neighbour and the plate's constraint.
struct Border
{
  TopoDS_Edge                            Edge;
  bool                                   IsForward = true;
  TopoDS_Face                            Neighbour;
  occ::handle<Adaptor3d_CurveOnSurface>  Curve;
  occ::handle<Geom_Surface>              Surface;
  occ::handle<Geom2d_Curve>              OnNeighbour;
  double                                 A = 0.0, B = 0.0;
  occ::handle<GeomPlate_CurveConstraint> Constraint;
  std::vector<double>                    Arc;

  void LayArc()
  {
    Arc.assign(THE_ARC_STEPS + 1, 0.0);
    gp_Pnt aPrev = Curve->Value(A);
    for (int k = 1; k <= THE_ARC_STEPS; ++k)
    {
      const gp_Pnt aNext = Curve->Value(A + (B - A) * k / THE_ARC_STEPS);
      Arc[k]             = Arc[k - 1] + aPrev.Distance(aNext);
      aPrev              = aNext;
    }
    const double aLength = Arc[THE_ARC_STEPS];
    for (double& aShare : Arc)
    {
      aShare /= aLength;
    }
  }

  //! The parameter of the edge at sigma.
  double U(const double theSigma) const
  {
    int aLo = 0, aHi = THE_ARC_STEPS;
    while (aHi - aLo > 1)
    {
      const int aMid = (aLo + aHi) / 2;
      (Arc[aMid] < theSigma ? aLo : aHi) = aMid;
    }
    const double aF = (theSigma - Arc[aLo]) / std::max(1.e-300, Arc[aHi] - Arc[aLo]);
    return A + (B - A) * (aLo + aF) / THE_ARC_STEPS;
  }

  gp_Pnt   P(const double theSigma) const { return Curve->Value(U(theSigma)); }
  gp_Pnt2d OnTheNeighbour(const double theSigma) const { return OnNeighbour->Value(U(theSigma)); }

  gp_Pnt2d OnThePlate(const double theSigma) const
  {
    const occ::handle<Adaptor2d_Curve2d> aProjected = Constraint->ProjectedCurve();
    return !aProjected.IsNull() ? aProjected->Value(U(theSigma))
                                : Constraint->Curve2dOnSurf()->Value(U(theSigma));
  }

  gp_Vec Normal(const double theSigma) const
  {
    const gp_Pnt2d anUV  = OnTheNeighbour(theSigma);
    const Jet      aJet  = JetOf(Surface, anUV.X(), anUV.Y());
    gp_Vec         aNorm = aJet.Su ^ aJet.Sv;
    aNorm.Normalize();
    return aNorm;
  }
};

//! A piece at the vertex between border I and border I + 1, seen through the bilinear Coons map of
//! its four sides into the plate's (u, v): side t = 0 along the first half of border I + 1, side
//! s = 0 along the second half of border I back to the vertex, sides s = 1 and t = 1 straight to
//! the centre.
struct Piece
{
  const Border* Before = nullptr;
  const Border* After  = nullptr;
  gp_XY         MidBefore, MidAfter, Centre;

  gp_XY Phi(const double theS, const double theT) const
  {
    const gp_XY aBottom = After->OnThePlate(0.5 * theS).XY();
    const gp_XY aLeft   = Before->OnThePlate(1.0 - 0.5 * theT).XY();
    const gp_XY aTop    = MidBefore + (Centre - MidBefore) * theS;
    const gp_XY aRight  = MidAfter + (Centre - MidAfter) * theT;
    const gp_XY aP00 = After->OnThePlate(0.0).XY(), aP10 = MidAfter, aP01 = MidBefore, aP11 = Centre;
    return aBottom * (1.0 - theT) + aTop * theT + aLeft * (1.0 - theS) + aRight * theS
           - (aP00 * ((1.0 - theS) * (1.0 - theT)) + aP10 * (theS * (1.0 - theT))
              + aP01 * ((1.0 - theS) * theT) + aP11 * (theS * theT));
  }
};

//! The plate seen through a piece: its value and derivatives in (s, t), by central differences of
//! the 2D map.
struct PieceJet
{
  gp_Pnt P;
  gp_Vec S, T, SS, TT, ST;
};

PieceJet PlateThrough(const occ::handle<Geom_Surface>& thePlate, const Piece& thePiece, const double theS, const double theT)
{
  const double aH    = 1.e-4;
  const auto   aMap  = [&](const double theA, const double theB) {
    return thePiece.Phi(std::min(1.0, std::max(0.0, theA)), std::min(1.0, std::max(0.0, theB)));
  };
  const double aS0 = std::max(0.0, std::min(1.0 - 2.0 * aH, theS - aH));
  const double aT0 = std::max(0.0, std::min(1.0 - 2.0 * aH, theT - aH));
  const gp_XY  aC  = thePiece.Phi(theS, theT);
  const gp_XY  aPs = (aMap(aS0 + 2 * aH, theT) - aMap(aS0, theT)) / (2 * aH);
  const gp_XY  aPt = (aMap(theS, aT0 + 2 * aH) - aMap(theS, aT0)) / (2 * aH);
  const gp_XY  aPss =
    (aMap(aS0 + 2 * aH, theT) - aMap(aS0 + aH, theT) * 2.0 + aMap(aS0, theT)) / (aH * aH);
  const gp_XY aPtt =
    (aMap(theS, aT0 + 2 * aH) - aMap(theS, aT0 + aH) * 2.0 + aMap(theS, aT0)) / (aH * aH);
  const gp_XY aPst = (aMap(aS0 + 2 * aH, aT0 + 2 * aH) - aMap(aS0 + 2 * aH, aT0) - aMap(aS0, aT0 + 2 * aH)
                      + aMap(aS0, aT0))
                     / (4 * aH * aH);
  const Jet aJ = JetOf(thePlate, aC.X(), aC.Y());
  PieceJet  aQ;
  aQ.P              = aJ.P;
  aQ.S              = aJ.Su * aPs.X() + aJ.Sv * aPs.Y();
  aQ.T              = aJ.Su * aPt.X() + aJ.Sv * aPt.Y();
  const auto second = [&](const gp_XY& theA, const gp_XY& theB, const gp_XY& theAB) {
    return aJ.Suu * (theA.X() * theB.X()) + aJ.Suv * (theA.X() * theB.Y() + theA.Y() * theB.X())
           + aJ.Svv * (theA.Y() * theB.Y()) + aJ.Su * theAB.X() + aJ.Sv * theAB.Y();
  };
  aQ.SS = second(aPs, aPs, aPss);
  aQ.TT = second(aPt, aPt, aPtt);
  aQ.ST = second(aPs, aPt, aPst);
  return aQ;
}

//! The B-spline basis of a piece: degree 5, the uniform knots and the one at THE_KNOT.
struct Basis
{
  std::vector<double>        Knots;
  NCollection_Array1<double> Flat;
  int                        Count = 0;

  Basis()
      : Flat(1, 1)
  {
    for (int i = 0; i <= THE_SPANS; ++i)
    {
      Knots.push_back(double(i) / THE_SPANS);
    }
    Knots.push_back(THE_KNOT);
    std::sort(Knots.begin(), Knots.end());
    Count = THE_DEGREE + int(Knots.size()) - 1;
    Flat.Resize(1, Count + THE_DEGREE + 1, false);
    int k = 1;
    for (int i = 0; i <= THE_DEGREE; ++i)
    {
      Flat(k++) = 0.0;
    }
    for (size_t i = 1; i + 1 < Knots.size(); ++i)
    {
      Flat(k++) = Knots[i];
    }
    for (int i = 0; i <= THE_DEGREE; ++i)
    {
      Flat(k++) = 1.0;
    }
  }

  //! The first index (from 0) and the values and first two derivatives of the functions not zero
  //! at theX.
  int Eval(const double theX, std::vector<double> (&theValues)[3]) const
  {
    math_Matrix aM(1, 3, 1, THE_DEGREE + 1);
    int         aFirst = 0;
    BSplCLib::EvalBsplineBasis(2, THE_DEGREE + 1, Flat, std::min(1.0, std::max(0.0, theX)), aFirst, aM);
    for (int d = 0; d < 3; ++d)
    {
      theValues[d].assign(THE_DEGREE + 1, 0.0);
      for (int i = 0; i <= THE_DEGREE; ++i)
      {
        theValues[d][i] = aM(d + 1, i + 1);
      }
    }
    return aFirst - 1;
  }
};

//! A row of the least squares: coefficients of unknowns, the value they should give, a weight.
struct Row
{
  std::vector<int>    Unknowns;
  std::vector<double> Values;
  double              Rhs    = 0.0;
  double              Weight = 1.0;
};

//! The normal equations of the rows, solved sparse: a row holds a few dozen unknowns of one piece
//! or of two beside a seam, so the unknowns are put in the reverse Cuthill-McKee order and the
//! equations factored by Cholesky within their envelope: 0.13 s for the 1764 unknowns of a corner
//! of three pieces and 0.71 s for the 3528 of one set back 3, against 2.0 s and 17.7 s by dense LU.
//! The smoothing of 1e-6 leaves directions all but free, which the two solve differently: |dk| R
//! across the borders 2.28e-2 against 2.13e-2 set back 3, 2.9e-4 against 4.1e-4 on legs 0.3.
class Normal
{
  //! the smallest pivot taken, the one below which the dense LU refused
  static constexpr double THE_PIVOT = 1.0e-20;

public:
  explicit Normal(const int theUnknowns)
      : myN(theUnknowns),
        myRowsOf(static_cast<size_t>(theUnknowns))
  {
  }

  void Add(const Row& theRow)
  {
    for (const int anUnknown : theRow.Unknowns)
    {
      myRowsOf[static_cast<size_t>(anUnknown)].push_back(static_cast<int>(myRows.size()));
    }
    myRows.push_back(theRow);
  }

  bool Solve(math_Vector& theX) const
  {
    const std::vector<int> anOrder = Ordered();
    if (static_cast<int>(anOrder.size()) != myN)
    {
      return false;
    }
    std::vector<int> aPlace(static_cast<size_t>(myN));
    for (int k = 0; k < myN; ++k)
    {
      aPlace[static_cast<size_t>(anOrder[static_cast<size_t>(k)])] = k;
    }
    // the envelope: row k of the lower triangle from its first unknown met in a row with it
    std::vector<int> aFirst(static_cast<size_t>(myN));
    for (int k = 0; k < myN; ++k)
    {
      aFirst[static_cast<size_t>(k)] = k;
    }
    for (const Row& aRow : myRows)
    {
      int aLow = myN;
      for (const int anUnknown : aRow.Unknowns)
      {
        aLow = std::min(aLow, aPlace[static_cast<size_t>(anUnknown)]);
      }
      for (const int anUnknown : aRow.Unknowns)
      {
        int& aF = aFirst[static_cast<size_t>(aPlace[static_cast<size_t>(anUnknown)])];
        aF      = std::min(aF, aLow);
      }
    }
    std::vector<size_t> aStart(static_cast<size_t>(myN) + 1, 0);
    for (int k = 0; k < myN; ++k)
    {
      aStart[static_cast<size_t>(k) + 1] =
        aStart[static_cast<size_t>(k)]
        + static_cast<size_t>(k - aFirst[static_cast<size_t>(k)] + 1);
    }
    // the entry (k, c), c in [aFirst[k], k]
    const auto anAt = [&aStart, &aFirst](const int theK, const int theC) {
      return aStart[static_cast<size_t>(theK)]
             + static_cast<size_t>(theC - aFirst[static_cast<size_t>(theK)]);
    };
    std::vector<double> aL(aStart.back(), 0.0), aB(static_cast<size_t>(myN), 0.0);
    for (const Row& aRow : myRows)
    {
      const double aW2 = aRow.Weight * aRow.Weight;
      for (size_t p = 0; p < aRow.Unknowns.size(); ++p)
      {
        const int aP = aPlace[static_cast<size_t>(aRow.Unknowns[p])];
        aB[static_cast<size_t>(aP)] += aW2 * aRow.Values[p] * aRow.Rhs;
        for (size_t q = 0; q < aRow.Unknowns.size(); ++q)
        {
          const int aQ = aPlace[static_cast<size_t>(aRow.Unknowns[q])];
          if (aQ <= aP)
          {
            aL[anAt(aP, aQ)] += aW2 * aRow.Values[p] * aRow.Values[q];
          }
        }
      }
    }
    // Cholesky within the envelope
    for (int i = 0; i < myN; ++i)
    {
      const int aFi = aFirst[static_cast<size_t>(i)];
      for (int j = aFi; j <= i; ++j)
      {
        const int aFrom = std::max(aFi, aFirst[static_cast<size_t>(j)]);
        double    aSum  = aL[anAt(i, j)];
        for (int k = aFrom; k < j; ++k)
        {
          aSum -= aL[anAt(i, k)] * aL[anAt(j, k)];
        }
        if (j < i)
        {
          aL[anAt(i, j)] = aSum / aL[anAt(j, j)];
        }
        else if (!(aSum > THE_PIVOT))
        {
          // a pole the rows leave free, or not a number
          return false;
        }
        else
        {
          aL[anAt(i, i)] = std::sqrt(aSum);
        }
      }
    }
    // L y = b, then L^T x = y
    for (int i = 0; i < myN; ++i)
    {
      double aSum = aB[static_cast<size_t>(i)];
      for (int k = aFirst[static_cast<size_t>(i)]; k < i; ++k)
      {
        aSum -= aL[anAt(i, k)] * aB[static_cast<size_t>(k)];
      }
      aB[static_cast<size_t>(i)] = aSum / aL[anAt(i, i)];
    }
    for (int i = myN - 1; i >= 0; --i)
    {
      aB[static_cast<size_t>(i)] /= aL[anAt(i, i)];
      for (int k = aFirst[static_cast<size_t>(i)]; k < i; ++k)
      {
        aB[static_cast<size_t>(k)] -= aL[anAt(i, k)] * aB[static_cast<size_t>(i)];
      }
    }
    for (int u = 0; u < myN; ++u)
    {
      const double aV = aB[static_cast<size_t>(aPlace[static_cast<size_t>(u)])];
      if (!std::isfinite(aV))
      {
        return false;
      }
      theX(theX.Lower() + u) = aV;
    }
    return true;
  }

private:
  //! The unknowns in the reverse Cuthill-McKee order: from an unknown of the fewest rows, breadth
  //! first through the rows they share, the neighbours of the fewest rows first, the whole
  //! reversed; an unknown of no row is left out, and the order comes short.
  std::vector<int> Ordered() const
  {
    std::vector<int>  anOrder;
    std::vector<bool> isSeen(static_cast<size_t>(myN), false), isRowSeen(myRows.size(), false);
    const auto        aDegree = [this](const int theU) {
      return myRowsOf[static_cast<size_t>(theU)].size();
    };
    for (;;)
    {
      int aSeed = -1;
      for (int u = 0; u < myN; ++u)
      {
        if (!isSeen[static_cast<size_t>(u)] && !myRowsOf[static_cast<size_t>(u)].empty()
            && (aSeed < 0 || aDegree(u) < aDegree(aSeed)))
        {
          aSeed = u;
        }
      }
      if (aSeed < 0)
      {
        break;
      }
      isSeen[static_cast<size_t>(aSeed)] = true;
      size_t aHead                       = anOrder.size();
      anOrder.push_back(aSeed);
      while (aHead < anOrder.size())
      {
        const int    aU     = anOrder[aHead++];
        const size_t aBegin = anOrder.size();
        for (const int aR : myRowsOf[static_cast<size_t>(aU)])
        {
          if (isRowSeen[static_cast<size_t>(aR)])
          {
            continue;
          }
          isRowSeen[static_cast<size_t>(aR)] = true;
          for (const int aV : myRows[static_cast<size_t>(aR)].Unknowns)
          {
            if (!isSeen[static_cast<size_t>(aV)])
            {
              isSeen[static_cast<size_t>(aV)] = true;
              anOrder.push_back(aV);
            }
          }
        }
        std::sort(
          anOrder.begin() + static_cast<std::ptrdiff_t>(aBegin),
          anOrder.end(),
          [&aDegree](const int theA, const int theB) { return aDegree(theA) < aDegree(theB); });
      }
    }
    std::reverse(anOrder.begin(), anOrder.end());
    return anOrder;
  }

  int                           myN;
  std::vector<Row>              myRows;
  std::vector<std::vector<int>> myRowsOf;
};

//! THE PIECES OF A CORNER fitted together: each to the plate through its map, its outer sides held
//! to the neighbours (the position, the cross derivative laid in the neighbour's tangent plane, the
//! normal curvature n . S_cc = II of the neighbour), its seams held G2 to the next piece through
//! the plate's own change of parameters between their maps. Empty where the solve fails.
std::vector<occ::handle<Geom_BSplineSurface>> FittedPieces(const occ::handle<Geom_Surface>& thePlate,
                                                           const std::vector<Piece>&        thePieces)
{
  const Basis aBasis;
  const int   aPieces = int(thePieces.size());
  const int   aPoles  = aBasis.Count * aBasis.Count;
  const int   anUnknowns = 3 * aPoles * aPieces;
  const auto  aVar       = [&](const int thePiece, const int theU, const int theV, const int theC) {
    return (thePiece * aPoles + theU * aBasis.Count + theV) * 3 + theC;
  };
  // a row of a coordinate (or, theDir given, of the dot with it) of the derivative (du, dv) of a
  // piece at (s, t), scaled
  const auto anAdd = [&](Row& theRow, const int thePiece, const double theS, const double theT, const int theDu,
                         const int theDv, const gp_Vec* theDir, const int theC, const double theScale) {
    std::vector<double> aBu[3], aBv[3];
    const int           aFu = aBasis.Eval(theS, aBu), aFv = aBasis.Eval(theT, aBv);
    for (int a = 0; a <= THE_DEGREE; ++a)
    {
      for (int b = 0; b <= THE_DEGREE; ++b)
      {
        const double aC = aBu[theDu][a] * aBv[theDv][b] * theScale;
        if (aC == 0.0)
        {
          continue;
        }
        if (theDir != nullptr)
        {
          for (int k = 0; k < 3; ++k)
          {
            theRow.Unknowns.push_back(aVar(thePiece, aFu + a, aFv + b, k));
            theRow.Values.push_back(aC * theDir->Coord(k + 1));
          }
        }
        else
        {
          theRow.Unknowns.push_back(aVar(thePiece, aFu + a, aFv + b, theC));
          theRow.Values.push_back(aC);
        }
      }
    }
  };
  Normal aSystem(anUnknowns);
  // the samples of the plate: inside every knot span, so that every pole sees it
  std::vector<double> aGrid;
  for (size_t q = 0; q + 1 < aBasis.Knots.size(); ++q)
  {
    for (int m = 0; m < THE_SPAN_SAMPLES; ++m)
    {
      aGrid.push_back(aBasis.Knots[q] + (aBasis.Knots[q + 1] - aBasis.Knots[q]) * m / THE_SPAN_SAMPLES);
    }
  }
  aGrid.push_back(1.0);
  for (int i = 0; i < aPieces; ++i)
  {
    const Piece& aPiece = thePieces[size_t(i)];
    for (const double aS : aGrid)
    {
      for (const double aT : aGrid)
      {
        const PieceJet aQ = PlateThrough(thePlate, aPiece, aS, aT);
        for (int c = 0; c < 3; ++c)
        {
          Row aRow;
          aRow.Rhs = aQ.P.Coord(c + 1);
          anAdd(aRow, i, aS, aT, 0, 0, nullptr, c, 1.0);
          aSystem.Add(aRow);
        }
      }
    }
    // the outer sides held to the neighbours: side t = 0 on the border after (sigma = s / 2), side
    // s = 0 on the border before (sigma = 1 - t / 2)
    for (int aSide = 0; aSide < 2; ++aSide)
    {
      for (int k = 0; k <= THE_STATIONS; ++k)
      {
        const double  aX = double(k) / THE_STATIONS;
        const double  aS = aSide == 0 ? aX : 0.0, aT = aSide == 0 ? 0.0 : aX;
        const Border& aB = aSide == 0 ? *aPiece.After : *aPiece.Before;
        const double  aSigma = aSide == 0 ? 0.5 * aX : 1.0 - 0.5 * aX;
        const gp_Pnt  aP     = aB.P(aSigma);
        const gp_Vec  aN     = aB.Normal(aSigma);
        const PieceJet aQ    = PlateThrough(thePlate, aPiece, aS, aT);
        gp_Vec         aW    = aSide == 0 ? aQ.T : aQ.S;
        aW                   = aW - aN * aW.Dot(aN);
        const gp_Pnt2d anUV  = aB.OnTheNeighbour(aSigma);
        double         aKn   = 0.0;
        gp_Vec         aNn;
        if (!NormalCurvature(JetOf(aB.Surface, anUV.X(), anUV.Y()), aW, aN, aKn, aNn))
        {
          return {};
        }
        const double anII = aKn * aW.SquareMagnitude();
        for (int c = 0; c < 3; ++c)
        {
          Row aRow;
          aRow.Rhs    = aP.Coord(c + 1);
          aRow.Weight = THE_SIDE_WEIGHT;
          anAdd(aRow, i, aS, aT, 0, 0, nullptr, c, 1.0);
          aSystem.Add(aRow);
        }
        if (aX < THE_CROSS_SKIP)
        {
          continue;
        }
        for (int c = 0; c < 3; ++c)
        {
          Row aRow;
          aRow.Rhs    = aW.Coord(c + 1);
          aRow.Weight = THE_SIDE_WEIGHT;
          anAdd(aRow, i, aS, aT, aSide == 0 ? 0 : 1, aSide == 0 ? 1 : 0, nullptr, c, 1.0);
          aSystem.Add(aRow);
        }
        Row aRow;
        aRow.Rhs    = anII;
        aRow.Weight = THE_SIDE_WEIGHT;
        anAdd(aRow, i, aS, aT, aSide == 0 ? 0 : 2, aSide == 0 ? 2 : 0, &aN, 0, 1.0);
        aSystem.Add(aRow);
      }
    }
    // the seam s = 1 of piece i is the seam t = 1 of the next, x running alike: held G2 through the
    // plate's change of parameters between the two maps, Q^i_s = al Q^j_t + be Q^j_s and
    // Q^i_ss = al^2 Q^j_tt + 2 al be Q^j_st + be^2 Q^j_ss + ga Q^j_t + de Q^j_s
    const int j = (i + 1) % aPieces;
    for (int k = 0; k <= THE_STATIONS; ++k)
    {
      const double   aX  = double(k) / THE_STATIONS;
      const PieceJet aQi = PlateThrough(thePlate, aPiece, 1.0, aX);
      const PieceJet aQj = PlateThrough(thePlate, thePieces[size_t(j)], aX, 1.0);
      const auto     aFit = [](const gp_Vec& theY, const gp_Vec& theE1, const gp_Vec& theE2, double& theC1,
                           double& theC2) {
        const double a11 = theE1.Dot(theE1), a12 = theE1.Dot(theE2), a22 = theE2.Dot(theE2);
        const double b1 = theY.Dot(theE1), b2 = theY.Dot(theE2), aD = a11 * a22 - a12 * a12;
        theC1 = (a22 * b1 - a12 * b2) / aD;
        theC2 = (a11 * b2 - a12 * b1) / aD;
      };
      double anAl = 0.0, aBe = 0.0, aGa = 0.0, aDe = 0.0;
      aFit(aQi.S, aQj.T, aQj.S, anAl, aBe);
      const gp_Vec aR = aQi.SS - (aQj.TT * (anAl * anAl) + aQj.ST * (2.0 * anAl * aBe) + aQj.SS * (aBe * aBe));
      aFit(aR, aQj.T, aQj.S, aGa, aDe);
      for (int c = 0; c < 3; ++c)
      {
        Row aValue;
        aValue.Weight = THE_SEAM_WEIGHT * 100.0;
        anAdd(aValue, i, 1.0, aX, 0, 0, nullptr, c, 1.0);
        anAdd(aValue, j, aX, 1.0, 0, 0, nullptr, c, -1.0);
        aSystem.Add(aValue);
        Row aFirst;
        aFirst.Weight = THE_SEAM_WEIGHT * 10.0;
        anAdd(aFirst, i, 1.0, aX, 1, 0, nullptr, c, 1.0);
        anAdd(aFirst, j, aX, 1.0, 0, 1, nullptr, c, -anAl);
        anAdd(aFirst, j, aX, 1.0, 1, 0, nullptr, c, -aBe);
        aSystem.Add(aFirst);
        Row aSecond;
        aSecond.Weight = THE_SEAM_WEIGHT;
        anAdd(aSecond, i, 1.0, aX, 2, 0, nullptr, c, 1.0);
        anAdd(aSecond, j, aX, 1.0, 0, 2, nullptr, c, -anAl * anAl);
        anAdd(aSecond, j, aX, 1.0, 1, 1, nullptr, c, -2.0 * anAl * aBe);
        anAdd(aSecond, j, aX, 1.0, 2, 0, nullptr, c, -aBe * aBe);
        anAdd(aSecond, j, aX, 1.0, 0, 1, nullptr, c, -aGa);
        anAdd(aSecond, j, aX, 1.0, 1, 0, nullptr, c, -aDe);
        aSystem.Add(aSecond);
      }
    }
  }
  // a weak smoothing of the poles by their second differences
  for (int i = 0; i < aPieces; ++i)
  {
    for (int a = 0; a < aBasis.Count; ++a)
    {
      for (int b = 0; b < aBasis.Count; ++b)
      {
        for (int c = 0; c < 3; ++c)
        {
          for (int aDir = 0; aDir < 2; ++aDir)
          {
            const int a0 = aDir == 0 ? a - 1 : a, a1 = aDir == 0 ? a + 1 : a;
            const int b0 = aDir == 0 ? b : b - 1, b1 = aDir == 0 ? b : b + 1;
            if (a0 < 0 || b0 < 0 || a1 >= aBasis.Count || b1 >= aBasis.Count)
            {
              continue;
            }
            Row aRow;
            aRow.Weight   = THE_SMOOTH_WEIGHT;
            aRow.Unknowns = {aVar(i, a0, b0, c), aVar(i, a, b, c), aVar(i, a1, b1, c)};
            aRow.Values   = {1.0, -2.0, 1.0};
            aSystem.Add(aRow);
          }
        }
      }
    }
  }
  math_Vector aX(1, anUnknowns);
  if (!aSystem.Solve(aX))
  {
    return {};
  }
  const int                  aKnots = int(aBasis.Knots.size());
  NCollection_Array1<double> aKnotValues(1, aKnots);
  NCollection_Array1<int>    aMults(1, aKnots);
  for (int i = 0; i < aKnots; ++i)
  {
    aKnotValues(i + 1) = aBasis.Knots[size_t(i)];
    aMults(i + 1)      = (i == 0 || i == aKnots - 1) ? THE_DEGREE + 1 : 1;
  }
  std::vector<occ::handle<Geom_BSplineSurface>> aSurfaces;
  for (int i = 0; i < aPieces; ++i)
  {
    NCollection_Array2<gp_Pnt> aPolesOf(1, aBasis.Count, 1, aBasis.Count);
    for (int a = 0; a < aBasis.Count; ++a)
    {
      for (int b = 0; b < aBasis.Count; ++b)
      {
        aPolesOf(a + 1, b + 1) = gp_Pnt(aX(aVar(i, a, b, 0) + 1), aX(aVar(i, a, b, 1) + 1), aX(aVar(i, a, b, 2) + 1));
      }
    }
    aSurfaces.push_back(
      new Geom_BSplineSurface(aPolesOf, aKnotValues, aKnotValues, aMults, aMults, THE_DEGREE, THE_DEGREE));
  }
  return aSurfaces;
}

} // namespace

namespace
{
using FaceImages = BRepFilletAPI_G2Corner::Images;
using EdgeFaces =
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>;

//! The borders of theCorner in the order of its one loop, each with its neighbour, its curve on the
//! neighbour and its constraint of order 2 added to thePlate; false where the corner has more than
//! one loop, fewer than three borders, or a border with no neighbour or no curve on it.
bool BordersOf(const TopoDS_Face&                               theCorner,
               const EdgeFaces& theEdgeFaces,
               GeomPlate_BuildPlateSurface&                     thePlate,
               std::vector<Border>&                             theBorders)
{
  int aWires = 0;
  for (TopExp_Explorer anExp(theCorner, TopAbs_WIRE); anExp.More(); anExp.Next())
  {
    ++aWires;
  }
  if (aWires != 1)
  {
    return false;
  }
  for (BRepTools_WireExplorer aWire(BRepTools::OuterWire(theCorner), theCorner); aWire.More(); aWire.Next())
  {
    const TopoDS_Edge& anEdge = aWire.Current();
    // a side collapsed to a point (the corner of a ball's sections closing on a vertex) is no border
    if (BRep_Tool::Degenerated(anEdge))
    {
      continue;
    }
    if (!theEdgeFaces.Contains(anEdge))
    {
      return false;
    }
    Border aB;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theEdgeFaces.FindFromKey(anEdge)); anIt.More(); anIt.Next())
    {
      if (!anIt.Value().IsSame(theCorner))
      {
        aB.Neighbour = TopoDS::Face(anIt.Value());
      }
    }
    if (aB.Neighbour.IsNull() || theEdgeFaces.FindFromKey(anEdge).Extent() != 2)
    {
      return false;
    }
    double aF = 0.0, aL = 0.0;
    aB.OnNeighbour = BRep_Tool::CurveOnSurface(anEdge, aB.Neighbour, aF, aL);
    aB.Surface     = BRep_Tool::Surface(aB.Neighbour);
    if (aB.OnNeighbour.IsNull() || aB.Surface.IsNull())
    {
      return false;
    }
    aB.Edge      = anEdge;
    aB.IsForward = aWire.Orientation() != TopAbs_REVERSED;
    aB.Curve     = new Adaptor3d_CurveOnSurface(new Geom2dAdaptor_Curve(aB.OnNeighbour, aF, aL),
                                            new GeomAdaptor_Surface(aB.Surface));
    aB.A          = aB.IsForward ? aF : aL;
    aB.B          = aB.IsForward ? aL : aF;
    aB.Constraint = new GeomPlate_CurveConstraint(aB.Curve, 2, THE_PLATE_POINTS, 1.e-4, 0.01, 0.1);
    thePlate.Add(aB.Constraint);
    aB.LayArc();
    theBorders.push_back(aB);
  }
  return theBorders.size() >= 3;
}

//! An edge cut at a parameter: its two pieces in the order of its parameter and the vertex between.
struct Cut
{
  TopoDS_Edge   Whole;
  TopoDS_Edge   First;
  TopoDS_Edge   Second;
  TopoDS_Vertex Middle;
};

bool CutAt(const TopoDS_Edge& theEdge, const double theAt, const double theTol, Cut& theCut)
{
  const TopoDS_Edge aWhole = TopoDS::Edge(theEdge.Oriented(TopAbs_FORWARD));
  double            aF = 0.0, aL = 0.0;
  occ::handle<Geom_Curve> aCurve = BRep_Tool::Curve(aWhole, aF, aL);
  if (aCurve.IsNull())
  {
    BRepLib::BuildCurve3d(aWhole, theTol);
    aCurve = BRep_Tool::Curve(aWhole, aF, aL);
  }
  if (aCurve.IsNull() || theAt <= aF || theAt >= aL)
  {
    return false;
  }
  TopoDS_Vertex aFirst, aLast;
  TopExp::Vertices(aWhole, aFirst, aLast);
  BRep_Builder aB;
  aB.MakeVertex(theCut.Middle, aCurve->Value(theAt), std::max(theTol, BRep_Tool::Tolerance(aWhole)));
  BRepBuilderAPI_MakeEdge aBefore(aCurve, aFirst, theCut.Middle, aF, theAt);
  BRepBuilderAPI_MakeEdge anAfter(aCurve, theCut.Middle, aLast, theAt, aL);
  if (!aBefore.IsDone() || !anAfter.IsDone())
  {
    return false;
  }
  theCut.Whole  = aWhole;
  theCut.First  = aBefore.Edge();
  theCut.Second = anAfter.Edge();
  return true;
}

//! theFace with the edge of theCut put on its two pieces, each given the curve the whole edge has
//! on the face; built facing forward, every wire forward and put in as it was stored, so a face
//! and a wire facing opposite ways turn no edge over.
TopoDS_Face CutInto(const TopoDS_Face& theFace, const Cut& theCut)
{
  BRep_Builder      aB;
  const TopoDS_Face anAhead = TopoDS::Face(theFace.Oriented(TopAbs_FORWARD));
  double            aPF = 0.0, aPL = 0.0;
  const occ::handle<Geom2d_Curve> aPC   = BRep_Tool::CurveOnSurface(theCut.Whole, anAhead, aPF, aPL);
  const double                    aTol  = BRep_Tool::Tolerance(theCut.Whole);
  TopoDS_Face                     anInto = TopoDS::Face(anAhead.EmptyCopied());
  for (const TopoDS_Edge& aPiece : {theCut.First, theCut.Second})
  {
    if (!aPC.IsNull())
    {
      aB.UpdateEdge(aPiece, aPC, anInto, aTol);
    }
    aB.UpdateEdge(aPiece, aTol);
  }
  for (TopoDS_Iterator aW(anAhead, false, false); aW.More(); aW.Next())
  {
    if (aW.Value().ShapeType() != TopAbs_WIRE)
    {
      aB.Add(anInto, aW.Value());
      continue;
    }
    const TopoDS_Shape aStored = aW.Value().Oriented(TopAbs_FORWARD);
    TopoDS_Wire        aWire   = TopoDS::Wire(aStored.EmptyCopied());
    for (TopoDS_Iterator anE(aStored, false, false); anE.More(); anE.Next())
    {
      const TopoDS_Shape& anEdge = anE.Value();
      if (!anEdge.IsSame(theCut.Whole))
      {
        aB.Add(aWire, anEdge);
      }
      else if (anEdge.Orientation() == TopAbs_REVERSED)
      {
        aB.Add(aWire, theCut.Second.Reversed());
        aB.Add(aWire, theCut.First.Reversed());
      }
      else
      {
        aB.Add(aWire, theCut.First);
        aB.Add(aWire, theCut.Second);
      }
    }
    aWire.Closed(aW.Value().Closed());
    aB.Add(anInto, aWire.Oriented(aW.Value().Orientation()));
  }
  return TopoDS::Face(anInto.Oriented(theFace.Orientation()));
}

//! The curve on a piece of the half of theBorder from theFrom to theTo (sigma), laid as the line
//! from theStart to theEnd in (s, t) and parameterised by the edge's own parameter.
occ::handle<Geom2d_Curve> HalfOnPiece(const Border&   theBorder,
                                      const double    theFrom,
                                      const double    theTo,
                                      const gp_Pnt2d& theStart,
                                      const gp_Pnt2d& theEnd)
{
  std::vector<double>   aParams;
  std::vector<gp_Pnt2d> aPoints;
  for (int k = 0; k < THE_PCURVE_POINTS; ++k)
  {
    const double aShare = double(k) / (THE_PCURVE_POINTS - 1);
    aParams.push_back(theBorder.U(theFrom + (theTo - theFrom) * aShare));
    aPoints.push_back(gp_Pnt2d(theStart.XY() + (theEnd.XY() - theStart.XY()) * aShare));
  }
  if (aParams.front() > aParams.back())
  {
    std::reverse(aParams.begin(), aParams.end());
    std::reverse(aPoints.begin(), aPoints.end());
  }
  occ::handle<NCollection_HArray1<gp_Pnt2d>> aPts = new NCollection_HArray1<gp_Pnt2d>(1, THE_PCURVE_POINTS);
  occ::handle<NCollection_HArray1<double>>   aPrm = new NCollection_HArray1<double>(1, THE_PCURVE_POINTS);
  for (int k = 0; k < THE_PCURVE_POINTS; ++k)
  {
    aPts->SetValue(k + 1, aPoints[size_t(k)]);
    aPrm->SetValue(k + 1, aParams[size_t(k)]);
  }
  Geom2dAPI_Interpolate aLay(aPts, aPrm, false, Precision::PConfusion());
  aLay.Perform();
  if (!aLay.IsDone())
  {
    return occ::handle<Geom2d_Curve>();
  }
  // built as the curve the function gives, not returned as the spline: GCC 11 does not convert a handle of a
  // derived class to one of its base on return
  return occ::handle<Geom2d_Curve>(aLay.Curve());
}

//! theEdge's curves made one parameter and its tolerance the distance they keep: the flag a new
//! edge is born with is taken off first, or nothing is computed (a seam of a corner of legs 0.3
//! keeps 1e-7 while the iso of the piece beyond it stands farther off, and the body is refused)
void HeldSameParameter(const TopoDS_Edge& theEdge)
{
  BRep_Builder().SameParameter(theEdge, false);
  BRepLib::SameParameter(theEdge, THE_HELD_GAP);
}

//! The faces of one corner laid as pieces: the pieces, each border's cut, and the faces of the
//! neighbours as they stand after the cuts (theCurrent, from the original face).
bool LayOneCorner(const TopoDS_Face&                               theCorner,
                  const EdgeFaces& theEdgeFaces,
                  FaceImages&                                      theCurrent,
                  NCollection_List<TopoDS_Shape>&                  thePieces)
{
  GeomPlate_BuildPlateSurface aPlate(THE_PLATE_DEGREE, THE_PLATE_POINTS, 1, 1.e-5, 1.e-4, 0.01, 0.1);
  std::vector<Border>         aBorders;
  if (!BordersOf(theCorner, theEdgeFaces, aPlate, aBorders))
  {
    return false;
  }
  aPlate.Perform();
  if (!aPlate.IsDone())
  {
    return false;
  }
  const occ::handle<Geom_Surface> aPlateSurface = aPlate.Surface();
  const int                       aN            = int(aBorders.size());
  // the centre: the mean of the contour in the plate's (u, v)
  gp_XY aCentre(0.0, 0.0);
  int   aSamples = 0;
  for (const Border& aB : aBorders)
  {
    for (int k = 0; k < 20; ++k)
    {
      aCentre += aB.OnThePlate(k / 20.0).XY();
      ++aSamples;
    }
  }
  aCentre /= aSamples;
  std::vector<Piece> aPieces(static_cast<size_t>(aN));
  for (int i = 0; i < aN; ++i)
  {
    Piece& aP     = aPieces[size_t(i)];
    aP.Before     = &aBorders[size_t(i)];
    aP.After      = &aBorders[size_t((i + 1) % aN)];
    aP.MidBefore  = aP.Before->OnThePlate(0.5).XY();
    aP.MidAfter   = aP.After->OnThePlate(0.5).XY();
    aP.Centre     = aCentre;
  }
  const std::vector<occ::handle<Geom_BSplineSurface>> aSurfaces = FittedPieces(aPlateSurface, aPieces);
  if (int(aSurfaces.size()) != aN)
  {
    return false;
  }
  for (int i = 0; i < aN; ++i)
  {
    for (int a = 0; a <= THE_PLATE_CHECKS; ++a)
    {
      for (int b = 0; b <= THE_PLATE_CHECKS; ++b)
      {
        const double aS = double(a) / THE_PLATE_CHECKS, aT = double(b) / THE_PLATE_CHECKS;
        const gp_Pnt aOnPlate = PlateThrough(aPlateSurface, aPieces[size_t(i)], aS, aT).P;
        if (!(aSurfaces[size_t(i)]->Value(aS, aT).Distance(aOnPlate) <= THE_PLATE_GAP))
        {
          return false;
        }
      }
    }
  }
  // the pieces stand near the face they replace and bend no more than the faces around them: a
  // plate of a contour it does not suit (the apex of a pyramid of four edges) goes wavy and off
  {
    Bnd_Box aBox;
    BRepBndLib::Add(theCorner, aBox);
    const double                    aReach  = THE_FACE_SHARE * std::sqrt(aBox.SquareExtent());
    const occ::handle<Geom_Surface> aWalked = BRep_Tool::Surface(theCorner);
    // within the bounds of the face, not on the whole surface it lies on
    double aWalkedU0 = 0.0, aWalkedU1 = 0.0, aWalkedV0 = 0.0, aWalkedV1 = 0.0;
    BRepTools::UVBounds(theCorner, aWalkedU0, aWalkedU1, aWalkedV0, aWalkedV1);
    double                          aAround = 0.0;
    for (const Border& aBd : aBorders)
    {
      for (int k = 0; k <= THE_PLATE_CHECKS; ++k)
      {
        const gp_Pnt2d anUV = aBd.OnTheNeighbour(double(k) / THE_PLATE_CHECKS);
        aAround             = std::max(aAround, BendAt(aBd.Surface, anUV.X(), anUV.Y()));
      }
    }
    for (int i = 0; i < aN; ++i)
    {
      for (int a = 0; a <= THE_PLATE_CHECKS; ++a)
      {
        for (int b = 0; b <= THE_PLATE_CHECKS; ++b)
        {
          const double aS = double(a) / THE_PLATE_CHECKS, aT = double(b) / THE_PLATE_CHECKS;
          if (!(BendAt(aSurfaces[size_t(i)], aS, aT) <= THE_BEND_RATIO * aAround))
          {
            return false;
          }
          if (a % 4 != 0 || b % 4 != 0)
          {
            continue;
          }
          GeomAPI_ProjectPointOnSurf anOn(aSurfaces[size_t(i)]->Value(aS, aT),
                                          aWalked,
                                          aWalkedU0,
                                          aWalkedU1,
                                          aWalkedV0,
                                          aWalkedV1);
          if (anOn.NbPoints() == 0 || !(anOn.LowerDistance() <= aReach))
          {
            return false;
          }
        }
      }
    }
  }
  // the borders cut at their middles, the halves in the direction of the loop
  BRep_Builder       aB;
  std::vector<Cut>   aCuts(static_cast<size_t>(aN));
  std::vector<TopoDS_Edge> aLoopFirst(static_cast<size_t>(aN)), aLoopSecond(static_cast<size_t>(aN));
  for (int i = 0; i < aN; ++i)
  {
    const Border& aBd = aBorders[size_t(i)];
    if (!CutAt(aBd.Edge, aBd.U(0.5), Precision::Confusion(), aCuts[size_t(i)]))
    {
      return false;
    }
    const Cut& aC          = aCuts[size_t(i)];
    aLoopFirst[size_t(i)]  = aBd.IsForward ? aC.First : TopoDS::Edge(aC.Second.Reversed());
    aLoopSecond[size_t(i)] = aBd.IsForward ? aC.Second : TopoDS::Edge(aC.First.Reversed());
  }
  // the centre and the seams from the middle of each border to it, laid on the piece before
  gp_XYZ aMean(0.0, 0.0, 0.0);
  for (const occ::handle<Geom_BSplineSurface>& aS : aSurfaces)
  {
    aMean += aS->Value(1.0, 1.0).XYZ();
  }
  TopoDS_Vertex aCentreVertex;
  aB.MakeVertex(aCentreVertex, gp_Pnt(aMean / aN), Precision::Confusion());
  std::vector<TopoDS_Edge> aSeams(static_cast<size_t>(aN));
  for (int k = 0; k < aN; ++k)
  {
    // seam k runs from the middle of border k: s = 1 of piece k - 1, t = 1 of piece k
    const occ::handle<Geom_BSplineSurface>& aOn = aSurfaces[size_t((k + aN - 1) % aN)];
    TopoDS_Edge                             aSeam;
    aB.MakeEdge(aSeam, aOn->UIso(1.0), Precision::Confusion());
    aB.Range(aSeam, 0.0, 1.0);
    aB.Add(aSeam, aCuts[size_t(k)].Middle.Oriented(TopAbs_FORWARD));
    aB.Add(aSeam, aCentreVertex.Oriented(TopAbs_REVERSED));
    aSeams[size_t(k)] = aSeam;
  }
  // the pieces: side t = 0 the first half of border i + 1, s = 1 the seam of border i + 1 out, t = 1
  // the seam of border i back, s = 0 the second half of border i
  const occ::handle<Geom_Surface> aCornerSurface = BRep_Tool::Surface(theCorner);
  for (int i = 0; i < aN; ++i)
  {
    const int     j     = (i + 1) % aN;
    const Border& aBefore = aBorders[size_t(i)];
    const Border& anAfter = aBorders[size_t(j)];
    TopoDS_Face   aFace;
    aB.MakeFace(aFace, aSurfaces[size_t(i)], Precision::Confusion());
    const occ::handle<Geom2d_Curve> aBottom =
      HalfOnPiece(anAfter, 0.0, 0.5, gp_Pnt2d(0.0, 0.0), gp_Pnt2d(1.0, 0.0));
    const occ::handle<Geom2d_Curve> aLeft =
      HalfOnPiece(aBefore, 0.5, 1.0, gp_Pnt2d(0.0, 1.0), gp_Pnt2d(0.0, 0.0));
    if (aBottom.IsNull() || aLeft.IsNull())
    {
      return false;
    }
    aB.UpdateEdge(aLoopFirst[size_t(j)], aBottom, aFace, Precision::Confusion());
    aB.UpdateEdge(aLoopSecond[size_t(i)], aLeft, aFace, Precision::Confusion());
    aB.UpdateEdge(aSeams[size_t(j)],
                  new Geom2d_Line(gp_Pnt2d(1.0, 0.0), gp_Dir2d(0.0, 1.0)),
                  aFace,
                  Precision::Confusion());
    aB.UpdateEdge(aSeams[size_t(i)],
                  new Geom2d_Line(gp_Pnt2d(0.0, 1.0), gp_Dir2d(1.0, 0.0)),
                  aFace,
                  Precision::Confusion());
    TopoDS_Wire aWire;
    aB.MakeWire(aWire);
    aB.Add(aWire, aLoopFirst[size_t(j)]);
    aB.Add(aWire, aSeams[size_t(j)]);
    aB.Add(aWire, aSeams[size_t(i)].Reversed());
    aB.Add(aWire, aLoopSecond[size_t(i)]);
    aWire.Closed(true);
    aB.Add(aFace, aWire);
    // the piece faces as the corner did: its normal at the middle against the corner's there
    const Jet          aJ = JetOf(aSurfaces[size_t(i)], 0.5, 0.5);
    gp_Vec             aPieceNormal = aJ.Su ^ aJ.Sv;
    GeomAPI_ProjectPointOnSurf anOn(aJ.P, aCornerSurface);
    if (anOn.NbPoints() == 0 || aPieceNormal.Magnitude() < 1.e-12)
    {
      return false;
    }
    double aU = 0.0, aV = 0.0;
    anOn.LowerDistanceParameters(aU, aV);
    const Jet aC = JetOf(aCornerSurface, aU, aV);
    gp_Vec    aCornerNormal = aC.Su ^ aC.Sv;
    if (theCorner.Orientation() == TopAbs_REVERSED)
    {
      aCornerNormal.Reverse();
    }
    if (aPieceNormal.Dot(aCornerNormal) <= 0.0)
    {
      return false;
    }
    thePieces.Append(aFace);
  }
  // the neighbours take the halves of their borders
  for (int i = 0; i < aN; ++i)
  {
    const TopoDS_Face& anOriginal = aBorders[size_t(i)].Neighbour;
    TopoDS_Face        aNow       = anOriginal;
    for (FaceImages::Iterator anIt(theCurrent); anIt.More(); anIt.Next())
    {
      for (NCollection_List<TopoDS_Shape>::Iterator anImage(anIt.Value()); anImage.More(); anImage.Next())
      {
        if (anIt.Key().IsSame(anOriginal))
        {
          aNow = TopoDS::Face(anImage.Value());
        }
      }
    }
    NCollection_List<TopoDS_Shape> aCut;
    aCut.Append(CutInto(aNow, aCuts[size_t(i)]));
    theCurrent.Bind(anOriginal, aCut);
  }
  for (const TopoDS_Edge& anEdge : aSeams)
  {
    HeldSameParameter(anEdge);
  }
  for (int i = 0; i < aN; ++i)
  {
    HeldSameParameter(aCuts[size_t(i)].First);
    HeldSameParameter(aCuts[size_t(i)].Second);
  }
  return true;
}

double VolumeOf(const TopoDS_Shape& theShape)
{
  GProp_GProps aProps;
  BRepGProp::VolumeProperties(theShape, aProps);
  return aProps.Mass();
}

//! The largest tolerance of an edge or a vertex of theShape.
double LoosestOf(const TopoDS_Shape& theShape)
{
  double aLoosest = 0.0;
  for (TopExp_Explorer anE(theShape, TopAbs_EDGE); anE.More(); anE.Next())
  {
    aLoosest = std::max(aLoosest, BRep_Tool::Tolerance(TopoDS::Edge(anE.Current())));
  }
  for (TopExp_Explorer aV(theShape, TopAbs_VERTEX); aV.More(); aV.Next())
  {
    aLoosest = std::max(aLoosest, BRep_Tool::Tolerance(TopoDS::Vertex(aV.Current())));
  }
  return aLoosest;
}

} // namespace

namespace
{
//! The tolerances of the vertices and the edges of a shape, kept to be given back to them.
class KeptTolerances
{
public:
  explicit KeptTolerances(const TopoDS_Shape& theShape)
  {
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aVertices, anEdges;
    TopExp::MapShapes(theShape, TopAbs_VERTEX, aVertices);
    TopExp::MapShapes(theShape, TopAbs_EDGE, anEdges);
    for (int i = 1; i <= aVertices.Extent(); ++i)
    {
      myVertices.push_back({aVertices(i), BRep_Tool::Tolerance(TopoDS::Vertex(aVertices(i)))});
    }
    for (int i = 1; i <= anEdges.Extent(); ++i)
    {
      myEdges.push_back({anEdges(i), BRep_Tool::Tolerance(TopoDS::Edge(anEdges(i)))});
    }
  }

  //! Each vertex and edge back at the tolerance it was kept with.
  void Restore() const
  {
    for (const Kept& aV : myVertices)
    {
      occ::down_cast<BRep_TVertex>(aV.Shape.TShape())->Tolerance(aV.Tolerance);
    }
    for (const Kept& anE : myEdges)
    {
      occ::down_cast<BRep_TEdge>(anE.Shape.TShape())->Tolerance(anE.Tolerance);
    }
  }

private:
  struct Kept
  {
    TopoDS_Shape Shape;
    double       Tolerance;
  };

  std::vector<Kept> myVertices, myEdges;
};

bool LayAll(const TopoDS_Shape&                   theShape,
            const NCollection_List<TopoDS_Shape>& theCorners,
            TopoDS_Shape&                         theResult,
            FaceImages&                           theImages)
{
  if (theCorners.IsEmpty())
  {
    return false;
  }
  try
  {
    OCC_CATCH_SIGNALS
    EdgeFaces anEdgeFaces;
    TopExp::MapShapesAndAncestors(theShape, TopAbs_EDGE, TopAbs_FACE, anEdgeFaces);
    FaceImages aNeighbours, aCorners;
    // what the walk left at each corner, read before the tolerances of the shared vertices grow
    NCollection_DataMap<TopoDS_Shape, double, TopTools_ShapeMapHasher> aCeilings;
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theCorners); anIt.More(); anIt.Next())
    {
      aCeilings.Bind(anIt.Value(), std::max(THE_HELD_GAP, LoosestOf(anIt.Value())));
    }
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(theCorners); anIt.More(); anIt.Next())
    {
      NCollection_List<TopoDS_Shape> aPieces;
      if (!LayOneCorner(TopoDS::Face(anIt.Value()), anEdgeFaces, aNeighbours, aPieces))
      {
        return false;
      }
      aCorners.Bind(anIt.Value(), aPieces);
    }
    // the shells again, face by face
    BRep_Builder    aB;
    TopoDS_Compound aSolids;
    aB.MakeCompound(aSolids);
    int aCount = 0;
    TopoDS_Shape anOnly;
    for (TopExp_Explorer aSolid(theShape, TopAbs_SOLID); aSolid.More(); aSolid.Next())
    {
      TopoDS_Solid aNew;
      aB.MakeSolid(aNew);
      for (TopoDS_Iterator aShell(aSolid.Current()); aShell.More(); aShell.Next())
      {
        TopoDS_Shell aNewShell;
        aB.MakeShell(aNewShell);
        for (TopoDS_Iterator aFace(aShell.Value()); aFace.More(); aFace.Next())
        {
          const TopoDS_Shape&                   aF       = aFace.Value();
          const NCollection_List<TopoDS_Shape>* anImages = aCorners.Seek(aF);
          if (anImages == nullptr)
          {
            anImages = aNeighbours.Seek(aF);
          }
          if (anImages == nullptr)
          {
            aB.Add(aNewShell, aF);
            continue;
          }
          for (NCollection_List<TopoDS_Shape>::Iterator anI(*anImages); anI.More(); anI.Next())
          {
            aB.Add(aNewShell, anI.Value());
          }
        }
        aNewShell.Closed(true);
        aB.Add(aNew, aNewShell);
      }
      aB.Add(aSolids, aNew);
      anOnly = aNew;
      ++aCount;
    }
    if (aCount != 1)
    {
      return false;
    }
    BRepLib::UpdateTolerances(anOnly, false);
    if (!BRepCheck_Analyzer(anOnly).IsValid())
    {
      return false;
    }
    // no edge or vertex of the pieces looser than the ceiling of a body held or than what the walk
    // left at the corner they replace
    for (FaceImages::Iterator anIt(aCorners); anIt.More(); anIt.Next())
    {
      const double aCeiling = aCeilings.Find(anIt.Key());
      for (NCollection_List<TopoDS_Shape>::Iterator aP(anIt.Value()); aP.More(); aP.Next())
      {
        if (!(LoosestOf(aP.Value()) <= aCeiling))
        {
          return false;
        }
      }
    }
    // a solid of positive volume: the pieces face as the corner did
    if (VolumeOf(anOnly) <= 0.0)
    {
      return false;
    }
    theResult = anOnly;
    for (FaceImages::Iterator anIt(aCorners); anIt.More(); anIt.Next())
    {
      theImages.Bind(anIt.Key(), anIt.Value());
    }
    for (FaceImages::Iterator anIt(aNeighbours); anIt.More(); anIt.Next())
    {
      theImages.Bind(anIt.Key(), anIt.Value());
    }
    return true;
  }
  catch (const Standard_Failure&)
  {
    return false;
  }
  catch (const std::bad_alloc&)
  {
    // the dense normal equations of a corner of many pieces (six: about 100 MB)
    return false;
  }
}
} // namespace

bool BRepFilletAPI_G2Corner::Lay(const TopoDS_Shape&                   theShape,
                                 const NCollection_List<TopoDS_Shape>& theCorners,
                                 TopoDS_Shape&                         theResult,
                                 Images&                               theImages)
{
  // the cuts and the tolerances made one write into the vertices and edges theShape shares with
  // the pieces: a lay refused gives them back as they were
  const KeptTolerances aKept(theShape);
  if (LayAll(theShape, theCorners, theResult, theImages))
  {
    return true;
  }
  aKept.Restore();
  return false;
}
