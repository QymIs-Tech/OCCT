// Copyright (c) 2025 OPEN CASCADE SAS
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

#include <Geom2d_Line.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2dHatch_Hatcher.hxx>
#include <Geom2dHatch_Intersector.hxx>
#include <gp_Dir2d.hxx>
#include <gp_Pnt2d.hxx>

#include <gtest/gtest.h>

namespace
{
//! A line of the plane through (theX, 0) along Y, bounded to [0, 1].
Geom2dAdaptor_Curve Line(const double theX)
{
  return Geom2dAdaptor_Curve(new Geom2d_Line(gp_Pnt2d(theX, 0.0), gp_Dir2d(0.0, 1.0)), 0.0, 1.0);
}
} // namespace

// An element added takes the first free index: the next one where none below is free, the lowest free where an
// element was taken out below the last, the last again where the last was taken out.
TEST(Geom2dHatch_Hatcher, AddElementTakesTheFirstFreeIndex)
{
  Geom2dHatch_Hatcher aHatcher(Geom2dHatch_Intersector(1.e-10, 1.e-10), 1.e-10, 1.e-10);
  for (int i = 1; i <= 5; ++i)
  {
    EXPECT_EQ(aHatcher.AddElement(Line(double(i)), TopAbs_FORWARD), i);
  }
  aHatcher.RemElement(2);
  aHatcher.RemElement(4);
  EXPECT_EQ(aHatcher.AddElement(Line(10.0), TopAbs_FORWARD), 2);
  EXPECT_EQ(aHatcher.AddElement(Line(11.0), TopAbs_FORWARD), 4);
  EXPECT_EQ(aHatcher.AddElement(Line(12.0), TopAbs_FORWARD), 6);
  aHatcher.RemElement(6);
  EXPECT_EQ(aHatcher.AddElement(Line(13.0), TopAbs_FORWARD), 6);
  aHatcher.ClrElements();
  EXPECT_EQ(aHatcher.AddElement(Line(14.0), TopAbs_FORWARD), 1);
}
