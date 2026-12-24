// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

// The points of a surface nearest to a point in space are sought from a grid of the surface that is
// recounted for every point asked. The answers are held against a sampling of the surface far
// denser than the grid, and do not depend on the points asked before.

#include <Extrema_GenExtPS.hxx>
#include <Extrema_POnSurf.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <Precision.hxx>
#include <gp_Ax3.hxx>
#include <gp_Pnt.hxx>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <vector>

namespace
{
//! A bicubic sheet 100 x 60 with waves 6 high.
occ::handle<Geom_BSplineSurface> wavySheet()
{
  constexpr int              THE_NB_SPANS = 9;
  NCollection_Array1<double> aKnots(1, THE_NB_SPANS + 1);
  NCollection_Array1<int>    aMults(1, THE_NB_SPANS + 1);
  for (int i = 1; i <= THE_NB_SPANS + 1; ++i)
  {
    aKnots(i) = i - 1;
    aMults(i) = i == 1 || i == THE_NB_SPANS + 1 ? 4 : 1;
  }
  constexpr int              THE_NB_POLES = THE_NB_SPANS + 3;
  NCollection_Array2<gp_Pnt> aPoles(1, THE_NB_POLES, 1, THE_NB_POLES);
  for (int i = 1; i <= THE_NB_POLES; ++i)
  {
    for (int j = 1; j <= THE_NB_POLES; ++j)
    {
      aPoles(i, j) = gp_Pnt(100.0 * (i - 1) / (THE_NB_POLES - 1),
                            60.0 * (j - 1) / (THE_NB_POLES - 1),
                            6.0 * std::sin(1.3 * i) * std::cos(0.9 * j));
    }
  }
  return new Geom_BSplineSurface(aPoles, aKnots, aKnots, aMults, aMults, 3, 3);
}

//! 200 x 200 points of a surface.
std::vector<gp_Pnt> samplesOf(const Adaptor3d_Surface& theSurface)
{
  constexpr int       THE_NB = 200;
  const double        aU     = theSurface.FirstUParameter();
  const double        aV     = theSurface.FirstVParameter();
  const double        aStepU = (theSurface.LastUParameter() - aU) / THE_NB;
  const double        aStepV = (theSurface.LastVParameter() - aV) / THE_NB;
  std::vector<gp_Pnt> aSamples;
  for (int i = 0; i <= THE_NB; ++i)
  {
    for (int j = 0; j <= THE_NB; ++j)
    {
      aSamples.push_back(theSurface.Value(aU + i * aStepU, aV + j * aStepV));
    }
  }
  return aSamples;
}

//! Points over, under, on and beside a surface.
std::vector<gp_Pnt> pointsRound(const Adaptor3d_Surface& theSurface)
{
  std::vector<gp_Pnt> aPoints;
  for (int i = 0; i < 7; ++i)
  {
    for (int j = 0; j < 7; ++j)
    {
      const double aU =
        theSurface.FirstUParameter()
        + (theSurface.LastUParameter() - theSurface.FirstUParameter()) * (0.03 + 0.155 * i);
      const double aV =
        theSurface.FirstVParameter()
        + (theSurface.LastVParameter() - theSurface.FirstVParameter()) * (0.05 + 0.15 * j);
      const gp_Pnt anOn = theSurface.Value(aU, aV);
      aPoints.push_back(anOn);
      aPoints.push_back(gp_Pnt(anOn.X() + 0.4, anOn.Y() - 0.3, anOn.Z() + 1.5));
      aPoints.push_back(gp_Pnt(anOn.X() - 1.1, anOn.Y() + 0.2, anOn.Z() - 2.5));
    }
  }
  return aPoints;
}

//! The nearest of the answers, or -1 where there is none.
int nearestOf(const Extrema_GenExtPS& theExtrema)
{
  int aNearest = -1;
  for (int i = 1; theExtrema.IsDone() && i <= theExtrema.NbExt(); ++i)
  {
    if (aNearest < 0 || theExtrema.SquareDistance(i) < theExtrema.SquareDistance(aNearest))
    {
      aNearest = i;
    }
  }
  return aNearest;
}
} // namespace

TEST(Extrema_GenExtPSTest, TheNearestPointIsNoFartherThanAnyOfADenseSampling)
{
  const occ::handle<Geom_Surface> aTorus = new Geom_ToroidalSurface(gp_Ax3(), 40.0, 7.0);
  const occ::handle<Geom_Surface> aSheet = wavySheet();
  for (const occ::handle<Geom_Surface>& aSurface : {aSheet, aTorus})
  {
    const GeomAdaptor_Surface anAdaptor(aSurface);
    const std::vector<gp_Pnt> aSamples = samplesOf(anAdaptor);
    Extrema_GenExtPS          anExtrema;
    anExtrema.SetFlag(Extrema_ExtFlag_MIN);
    anExtrema.Initialize(anAdaptor, 32, 32, 1.e-9, 1.e-9);
    for (const gp_Pnt& aPoint : pointsRound(anAdaptor))
    {
      anExtrema.Perform(aPoint);
      const int aNearest = nearestOf(anExtrema);
      ASSERT_GT(aNearest, 0);
      double aSampled = Precision::Infinite();
      for (const gp_Pnt& aSample : aSamples)
      {
        aSampled = std::min(aSampled, aPoint.SquareDistance(aSample));
      }
      EXPECT_LE(anExtrema.SquareDistance(aNearest), aSampled + 1.e-9);
      double aU, aV;
      anExtrema.Point(aNearest).Parameter(aU, aV);
      EXPECT_NEAR(anAdaptor.Value(aU, aV).SquareDistance(aPoint),
                  anExtrema.SquareDistance(aNearest),
                  1.e-9);
    }
  }
}

// The grid keeps what was counted for the point before: an answer after any other points is the one
// of a new search, to the last bit and in the same order.
TEST(Extrema_GenExtPSTest, AnAnswerDoesNotDependOnThePointsAskedBefore)
{
  const GeomAdaptor_Surface anAdaptor(wavySheet());
  for (const Extrema_ExtFlag aFlag :
       {Extrema_ExtFlag_MIN, Extrema_ExtFlag_MAX, Extrema_ExtFlag_MINMAX})
  {
    Extrema_GenExtPS aKept;
    aKept.SetFlag(aFlag);
    aKept.Initialize(anAdaptor, 24, 17, 1.e-9, 1.e-9);
    int aNbFound = 0;
    for (const gp_Pnt& aPoint : pointsRound(anAdaptor))
    {
      aKept.Perform(aPoint);
      Extrema_GenExtPS aNew;
      aNew.SetFlag(aFlag);
      aNew.Initialize(anAdaptor, 24, 17, 1.e-9, 1.e-9);
      aNew.Perform(aPoint);
      ASSERT_EQ(aKept.IsDone(), aNew.IsDone());
      ASSERT_EQ(aKept.NbExt(), aNew.NbExt());
      for (int i = 1; i <= aNew.NbExt(); ++i)
      {
        double aU1, aV1, aU2, aV2;
        aKept.Point(i).Parameter(aU1, aV1);
        aNew.Point(i).Parameter(aU2, aV2);
        EXPECT_EQ(aKept.SquareDistance(i), aNew.SquareDistance(i));
        EXPECT_EQ(aU1, aU2);
        EXPECT_EQ(aV1, aV2);
        ++aNbFound;
      }
    }
    EXPECT_GT(aNbFound, 100) << "flag " << static_cast<int>(aFlag);
  }
}
