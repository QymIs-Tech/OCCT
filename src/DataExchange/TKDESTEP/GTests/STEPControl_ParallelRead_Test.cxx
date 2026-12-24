// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

// A STEP file is read on every core: its text by parts, its records, their references and checks by
// portions of 4096, its solids each by itself. What is read is what one thread reads.

#include <gtest/gtest.h>

#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <GProp_GProps.hxx>
#include <Interface_Check.hxx>
#include <Interface_CheckIterator.hxx>
#include <Interface_CheckTool.hxx>
#include <Interface_EntityIterator.hxx>
#include <Interface_GTool.hxx>
#include <Interface_Graph.hxx>
#include <Interface_HGraph.hxx>
#include <Message_ProgressIndicator.hxx>
#include <OSD_Parallel.hxx>
#include <STEPCAFControl_Reader.hxx>
#include <STEPControl_Reader.hxx>
#include <STEPControl_Writer.hxx>
#include <StepBasic_ProductDefinition.hxx>
#include <StepBasic_SiUnitAndLengthUnit.hxx>
#include <StepData_StepModel.hxx>
#include <StepGeom_BoundedCurve.hxx>
#include <StepGeom_CartesianPoint.hxx>
#include <StepGeom_Polyline.hxx>
#include <StepRepr_NextAssemblyUsageOccurrence.hxx>
#include <StepShape_VertexPoint.hxx>
#include <TCollection_HAsciiString.hxx>
#include <TDocStd_Document.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>
#include <Transfer_TransientProcess.hxx>
#include <XCAFDoc_DocumentTool.hxx>
#include <XCAFDoc_ShapeTool.hxx>
#include <XSControl_TransferReader.hxx>
#include <XSControl_WorkSession.hxx>
#include <gp_Ax2.hxx>

#include <algorithm>
#include <atomic>
#include <sstream>
#include <string>
#include <vector>

namespace
{
const char* THE_HEAD =
  "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n"
  "FILE_NAME('','',(''),(''),'','','');\n"
  "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n";
const char* THE_TAIL = "ENDSEC;\nEND-ISO-10303-21;\n";

//! The label and the text of a point record, its X the number of the record.
std::string pointRecord(const int theNumber, const std::string& theName)
{
  return "#" + std::to_string(theNumber) + "=CARTESIAN_POINT('" + theName + "',("
         + std::to_string(theNumber) + ".,0.,0.));\n";
}

occ::handle<StepData_StepModel> readText(STEPControl_Reader& theReader, const std::string& theText)
{
  std::istringstream aStream(theText);
  EXPECT_EQ(theReader.ReadStream("text", aStream), IFSelect_RetDone);
  return occ::down_cast<StepData_StepModel>(theReader.WS()->Model());
}

//! The bytes of a file of theNb boxes 10 x 10 x (1 .. theNb), each a root of its own.
std::string boxesFile(const int theNb)
{
  STEPControl_Writer aWriter;
  for (int anIndex = 1; anIndex <= theNb; ++anIndex)
  {
    const gp_Ax2 aPlace(gp_Pnt(20.0 * anIndex, 0.0, 0.0), gp::DZ());
    EXPECT_EQ(
      aWriter.Transfer(BRepPrimAPI_MakeBox(aPlace, 10.0, 10.0, anIndex).Shape(), STEPControl_AsIs),
      IFSelect_RetDone);
  }
  std::ostringstream aStream;
  EXPECT_EQ(aWriter.WriteStream(aStream), IFSelect_RetDone);
  return aStream.str();
}

void expectBoxes(STEPControl_Reader& theReader, const int theNb)
{
  ASSERT_EQ(theReader.NbShapes(), theNb);
  for (int anIndex = 1; anIndex <= theNb; ++anIndex)
  {
    const TopoDS_Shape                                            aShape = theReader.Shape(anIndex);
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
    TopExp::MapShapes(aShape, TopAbs_FACE, aFaces);
    EXPECT_EQ(aFaces.Extent(), 6) << "box " << anIndex;
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(aShape, aProps);
    EXPECT_NEAR(aProps.Mass(), 100.0 * anIndex, 1.e-6) << "box " << anIndex;
  }
}

//! Asks to stop once it was asked theAfter times.
class StopAfter : public Message_ProgressIndicator
{
public:
  explicit StopAfter(const int theAfter)
      : myLeft(theAfter)
  {
  }

  bool UserBreak() override { return myLeft.fetch_sub(1) <= 0; }

  //! Whether it said to stop.
  bool HasStopped() const { return myLeft < 0; }

  void Show(const Message_ProgressScope&, const bool) override {}

private:
  std::atomic<int> myLeft;
};

//! Counts how many times it was asked and never stops.
class CountAsks : public Message_ProgressIndicator
{
public:
  bool UserBreak() override
  {
    ++myCount;
    return false;
  }

  void Show(const Message_ProgressScope&, const bool) override {}

  int Count() const { return myCount; }

private:
  std::atomic<int> myCount{0};
};

//! A file of theNb points, their names long enough for 160000 of them to be read by parts.
std::string pointsFile(const int theNb)
{
  std::string aText = THE_HEAD;
  for (int anIndex = 1; anIndex <= theNb; ++anIndex)
  {
    aText += pointRecord(anIndex, "a name to make the text a long one");
  }
  return aText + THE_TAIL;
}

//! A document for the parts of a file.
occ::handle<TDocStd_Document> partsDocument()
{
  const occ::handle<TDocStd_Document> aDocument = new TDocStd_Document("BinXCAF");
  XCAFDoc_DocumentTool::Set(aDocument->Main());
  return aDocument;
}
} // namespace

TEST(STEPControl_ParallelReadTest, ManySolidsComeInTheirOrderEachItself)
{
  STEPControl_Reader aReader;
  std::istringstream aStream(boxesFile(60));
  ASSERT_EQ(aReader.ReadStream("boxes", aStream), IFSelect_RetDone);
  EXPECT_EQ(aReader.TransferRoots(), 60);
  expectBoxes(aReader, 60);
}

// A transfer stopped at any moment and asked again gives whole solids: none of those left halfway.
TEST(STEPControl_ParallelReadTest, ATransferStoppedAndAskedAgainGivesWholeSolids)
{
  const std::string aText = boxesFile(12);
  for (int anAfter = 1; anAfter < 240; anAfter += 3)
  {
    STEPControl_Reader aReader;
    std::istringstream aStream(aText);
    ASSERT_EQ(aReader.ReadStream("boxes", aStream), IFSelect_RetDone);
    const occ::handle<StopAfter> aStop = new StopAfter(anAfter);
    aReader.TransferRoots(aStop->Start());
    // the actor stays, with whatever it prepared; what it bound goes
    aReader.ClearShapes();
    const occ::handle<Transfer_TransientProcess> aProcess = new Transfer_TransientProcess(1000);
    aProcess->SetModel(aReader.WS()->Model());
    aProcess->SetGraph(aReader.WS()->HGraph());
    aReader.WS()->TransferReader()->SetTransientProcess(aProcess);
    aReader.TransferRoots();
    SCOPED_TRACE(anAfter);
    expectBoxes(aReader, 12);
  }
}

// A text past 8 MB is parsed by parts. Its texts hold what looks like the end of a record, a
// comment and a doubled quote; a second file stands after the end of the first and is not read.
TEST(STEPControl_ParallelReadTest, ALongTextGivesItsRecordsInTheirOrder)
{
  constexpr int THE_NB = 160000;
  std::string   aText  = THE_HEAD;
  for (int anIndex = 1; anIndex <= THE_NB; ++anIndex)
  {
    aText += pointRecord(anIndex, "a;\n#7=X /* it''s #8;");
    if (anIndex % 1000 == 0)
    {
      aText += "/* a comment; it's\n#9=OPEN ( */\r\n";
    }
  }
  aText += THE_TAIL;
  aText += THE_HEAD;
  for (int anIndex = 1; anIndex <= THE_NB; ++anIndex)
  {
    aText += pointRecord(THE_NB + anIndex, "of another file");
  }
  aText += THE_TAIL;
  ASSERT_GT(aText.size(), size_t(8) << 20);

  STEPControl_Reader                    aReader;
  const occ::handle<StepData_StepModel> aModel = readText(aReader, aText);
  ASSERT_FALSE(aModel.IsNull());
  ASSERT_EQ(aModel->NbEntities(), THE_NB);
  int aNbAstray = 0;
  for (int anIndex = 1; anIndex <= THE_NB; ++anIndex)
  {
    const occ::handle<StepGeom_CartesianPoint> aPoint =
      occ::down_cast<StepGeom_CartesianPoint>(aModel->Value(anIndex));
    if (aPoint.IsNull() || aPoint->CoordinatesValue(1) != anIndex
        || aModel->IdentLabel(aPoint) != anIndex)
    {
      ++aNbAstray;
    }
  }
  EXPECT_EQ(aNbAstray, 0);
}

// A broken record in the middle of a long text is told of, and the records round it are read.
TEST(STEPControl_ParallelReadTest, ABrokenRecordOfALongTextIsToldOf)
{
  constexpr int THE_NB = 160000;
  std::string   aLong  = THE_HEAD;
  std::string   aShort = THE_HEAD;
  for (int anIndex = 1; anIndex <= THE_NB; ++anIndex)
  {
    const std::string aRecord = anIndex == THE_NB / 2
                                  ? "#" + std::to_string(anIndex) + "=CARTESIAN_POINT('',(1.,,;\n"
                                  : pointRecord(anIndex, "a name to make the text a long one");
    aLong += aRecord;
    if (anIndex > THE_NB / 2 - 50 && anIndex < THE_NB / 2 + 50)
    {
      aShort += aRecord;
    }
  }
  aLong += THE_TAIL;
  aShort += THE_TAIL;
  ASSERT_GT(aLong.size(), size_t(8) << 20);

  STEPControl_Reader                    aLongReader, aShortReader;
  const occ::handle<StepData_StepModel> aModel     = readText(aLongReader, aLong);
  const occ::handle<StepData_StepModel> anExpected = readText(aShortReader, aShort);
  EXPECT_GE(anExpected->GlobalCheck()->NbFails(), 1);
  EXPECT_EQ(aModel->GlobalCheck()->NbFails(), anExpected->GlobalCheck()->NbFails());
  EXPECT_EQ(THE_NB - aModel->NbEntities(), 99 - anExpected->NbEntities());
}

// What a text of a wrong control directive warns of goes to the one check of the file, once for
// each.
TEST(STEPControl_ParallelReadTest, EveryWrongTextIsWarnedOfOnce)
{
  constexpr int THE_NB = 20000;
  std::string   aText  = THE_HEAD;
  int           aNbBad = 0;
  for (int anIndex = 1; anIndex <= THE_NB; ++anIndex)
  {
    const bool isBad = anIndex % 7 == 0;
    aNbBad += isBad ? 1 : 0;
    aText += pointRecord(anIndex, isBad ? "\\X2\\041F0\\X0\\ end" : "plain");
  }
  aText += THE_TAIL;
  STEPControl_Reader                    aReader;
  const occ::handle<StepData_StepModel> aModel = readText(aReader, aText);
  ASSERT_EQ(aModel->NbEntities(), THE_NB);
  EXPECT_EQ(aModel->GlobalCheck()->NbWarnings(), aNbBad);
}

// A usage that names the shape of a product instead of the product takes the product of that shape:
// the shape is the last record of one portion, the usage the first of the next.
TEST(STEPControl_ParallelReadTest, AUsageFindsTheProductThroughItsShape)
{
  constexpr int THE_PORTION = 4096;
  std::string   aText       = THE_HEAD;
  aText += "#1=PRODUCT_DEFINITION('one','',$,$);\n#2=PRODUCT_DEFINITION('two','',$,$);\n";
  for (int anIndex = 3; anIndex < THE_PORTION; ++anIndex)
  {
    aText += pointRecord(anIndex, "");
  }
  aText += "#4096=PRODUCT_DEFINITION_SHAPE('','',#1);\n";
  aText += "#4097=NEXT_ASSEMBLY_USAGE_OCCURRENCE('u','u','',#4096,#2,$);\n";
  for (int anIndex = THE_PORTION + 2; anIndex < 3 * THE_PORTION; ++anIndex)
  {
    aText += pointRecord(anIndex, "");
  }
  aText += THE_TAIL;
  STEPControl_Reader                                      aReader;
  const occ::handle<StepData_StepModel>                   aModel = readText(aReader, aText);
  const occ::handle<StepRepr_NextAssemblyUsageOccurrence> aUsage =
    occ::down_cast<StepRepr_NextAssemblyUsageOccurrence>(aModel->Value(THE_PORTION + 1));
  ASSERT_FALSE(aUsage.IsNull());
  ASSERT_FALSE(aUsage->RelatingProductDefinition().IsNull());
  EXPECT_STREQ(aUsage->RelatingProductDefinition()->Id()->ToCString(), "one");
}

// Every entity that fails its check is told with its words, in a short model and in a long one.
TEST(STEPControl_ParallelReadTest, EveryFailedCheckKeepsItsWords)
{
  for (const int aNb : {10, 4095, 4097, 10000})
  {
    std::string aText = THE_HEAD;
    for (int anIndex = 1; anIndex <= aNb; ++anIndex)
    {
      aText += anIndex % 5 == 0 ? "#" + std::to_string(anIndex) + "=EDGE_LOOP('',());\n"
                                : pointRecord(anIndex, "");
    }
    aText += THE_TAIL;
    STEPControl_Reader                    aReader;
    const occ::handle<StepData_StepModel> aModel = readText(aReader, aText);
    ASSERT_EQ(aModel->NbEntities(), aNb);
    Interface_CheckTool     aTool(aReader.WS()->HGraph());
    Interface_CheckIterator aList   = aTool.VerifyCheckList();
    int                     aNbTold = 0;
    int                     aBefore = 0;
    for (aList.Start(); aList.More(); aList.Next())
    {
      EXPECT_GT(aList.Number(), aBefore);
      aBefore = aList.Number();
      EXPECT_EQ(aList.Number() % 5, 0);
      EXPECT_GE(aList.Value()->NbFails(), 1) << "entity " << aList.Number() << " of " << aNb;
      ++aNbTold;
    }
    EXPECT_EQ(aNbTold, aNb / 5);
  }
}

// Every stage of a long reading asks whether to stop at least once for its portion: the text by the
// megabyte, the records, their references and entities, the graph and the checks by 4096.
TEST(STEPControl_ParallelReadTest, ALongReadingAsksWhetherToStopInEveryStage)
{
  constexpr int     THE_NB = 160000;
  const std::string aText  = pointsFile(THE_NB);
  ASSERT_GT(aText.size(), size_t(8) << 20);

  STEPControl_Reader           aReader;
  std::istringstream           aStream(aText);
  const occ::handle<CountAsks> aCount = new CountAsks;
  ASSERT_EQ(aReader.ReadStream("points", aStream, aCount->Start()), IFSelect_RetDone);
  EXPECT_EQ(aReader.Model()->NbEntities(), THE_NB);

  // the records set and referred, two for each entity here, recognised, analysed, loaded; the
  // graph; the checks: each asks for its portions of 4096, the rest are of the text and the marks
  // of progress.
  // Half the asks of one stage below the whole count, so a stage that asks nothing is seen.
  constexpr int THE_NB_ASKS       = 442;
  constexpr int THE_NB_OF_A_STAGE = THE_NB / 4096 + 1;
  EXPECT_GE(aCount->Count(), THE_NB_ASKS - THE_NB_OF_A_STAGE / 2);
}

// A reading stopped at any moment says so and keeps nothing, and the next one of the same reader
// gives the whole file.
TEST(STEPControl_ParallelReadTest, AReadingStoppedAnywhereKeepsNothingAndTheNextIsWhole)
{
  for (const int aNb : {5000, 160000})
  {
    const std::string            aText  = pointsFile(aNb);
    const occ::handle<CountAsks> aCount = new CountAsks;
    {
      STEPControl_Reader aReader;
      std::istringstream aStream(aText);
      ASSERT_EQ(aReader.ReadStream("points", aStream, aCount->Start()), IFSelect_RetDone);
    }
    const int aNbAsks = aCount->Count();
    ASSERT_GT(aNbAsks, 5);
    for (int aStep = 0; aStep <= 20; ++aStep)
    {
      const int anAfter = (aNbAsks - 1) * aStep / 20;
      SCOPED_TRACE(std::to_string(aNb) + " points, stopped after " + std::to_string(anAfter));
      STEPControl_Reader           aReader;
      std::istringstream           aStream(aText);
      const occ::handle<StopAfter> aStop   = new StopAfter(anAfter);
      const IFSelect_ReturnStatus  aStatus = aReader.ReadStream("points", aStream, aStop->Start());
      ASSERT_TRUE(aStop->HasStopped());
      EXPECT_EQ(aStatus, IFSelect_RetStop);
      EXPECT_TRUE(aReader.Model().IsNull() || aReader.Model()->NbEntities() == 0);

      const occ::handle<StepData_StepModel> aModel = readText(aReader, aText);
      ASSERT_FALSE(aModel.IsNull());
      EXPECT_EQ(aModel->NbEntities(), aNb);
      EXPECT_EQ(aModel->GlobalCheck()->NbFails(), 0);
    }
  }
}

// A file brought into a document and stopped at any moment, the names and the colours included, is
// not said to have come.
TEST(STEPControl_ParallelReadTest, ADocumentStoppedAnywhereIsNotSaidToHaveCome)
{
  constexpr int                THE_NB = 12;
  const std::string            aText  = boxesFile(THE_NB);
  const occ::handle<CountAsks> aCount = new CountAsks;
  {
    STEPCAFControl_Reader aReader;
    std::istringstream    aStream(aText);
    ASSERT_EQ(aReader.ReadStream("boxes", aStream), IFSelect_RetDone);
    const occ::handle<TDocStd_Document> aDocument = partsDocument();
    ASSERT_TRUE(aReader.Transfer(aDocument, aCount->Start()));
    NCollection_Sequence<TDF_Label> aParts;
    XCAFDoc_DocumentTool::ShapeTool(aDocument->Main())->GetFreeShapes(aParts);
    EXPECT_EQ(aParts.Length(), THE_NB);
  }
  const int aNbAsks = aCount->Count();
  ASSERT_GT(aNbAsks, THE_NB);
  for (int aStep = 0; aStep <= 40; ++aStep)
  {
    const int             anAfter = (aNbAsks - 1) * aStep / 40;
    STEPCAFControl_Reader aReader;
    std::istringstream    aStream(aText);
    ASSERT_EQ(aReader.ReadStream("boxes", aStream), IFSelect_RetDone);
    const occ::handle<StopAfter> aStop = new StopAfter(anAfter);
    // the solids are made side by side: the last of the asks may not come
    const bool hasCome = aReader.Transfer(partsDocument(), aStop->Start());
    EXPECT_EQ(hasCome, !aStop->HasStopped()) << "after " << anAfter;
  }
}

// A reference to a record of any portion, before or after the one that refers, finds its record,
// alone and in a list; the identifiers follow one another or lie far apart.
TEST(STEPControl_ParallelReadTest, ReferencesOfEveryPortionFindTheirRecords)
{
  constexpr int THE_NB = 30000; // points, vertices, polylines in turn
  for (const int aStep : {1, 1000})
  {
    SCOPED_TRACE("identifiers by " + std::to_string(aStep));
    const auto aLabel = [aStep](const int theNumber) {
      return "#" + std::to_string(theNumber * aStep);
    };
    // the point of the vertex or of the polyline theNumber: as far from it as the file is long
    const auto  aFar  = [](const int theNumber) { return (THE_NB - theNumber) / 3 * 3 + 1; };
    std::string aText = THE_HEAD;
    for (int aNumber = 1; aNumber <= THE_NB; ++aNumber)
    {
      aText += aLabel(aNumber);
      if (aNumber % 3 == 1)
      {
        aText += "=CARTESIAN_POINT('',(" + std::to_string(aNumber) + ".,0.,0.));\n";
      }
      else if (aNumber % 3 == 2)
      {
        aText += "=VERTEX_POINT('v'," + aLabel(aFar(aNumber)) + ");\n";
      }
      else
      {
        aText += "=POLYLINE('p',(" + aLabel(aNumber - 2) + "," + aLabel(aFar(aNumber)) + "));\n";
      }
    }
    aText += THE_TAIL;
    STEPControl_Reader                    aReader;
    const occ::handle<StepData_StepModel> aModel = readText(aReader, aText);
    ASSERT_EQ(aModel->NbEntities(), THE_NB);
    EXPECT_EQ(aModel->GlobalCheck()->NbFails(), 0);
    int aNbAstray = 0;
    for (int aNumber = 1; aNumber <= THE_NB; ++aNumber)
    {
      const occ::handle<Standard_Transient>& anEntity = aModel->Value(aNumber);
      bool isRight = aModel->IdentLabel(anEntity) == aNumber * aStep;
      if (aNumber % 3 == 2)
      {
        const occ::handle<StepShape_VertexPoint> aVertex =
          occ::down_cast<StepShape_VertexPoint>(anEntity);
        isRight =
          isRight && !aVertex.IsNull() && aVertex->VertexGeometry() == aModel->Value(aFar(aNumber));
      }
      else if (aNumber % 3 == 0)
      {
        const occ::handle<StepGeom_Polyline> aLine = occ::down_cast<StepGeom_Polyline>(anEntity);
        isRight = isRight && !aLine.IsNull() && aLine->NbPoints() == 2
                  && aLine->PointsValue(1) == aModel->Value(aNumber - 2)
                  && aLine->PointsValue(2) == aModel->Value(aFar(aNumber));
      }
      aNbAstray += isRight ? 0 : 1;
    }
    EXPECT_EQ(aNbAstray, 0);
  }
}

// References that lead nowhere are told in the order of the file, whichever portion met them first.
TEST(STEPControl_ParallelReadTest, LostReferencesAreToldInTheOrderOfTheFile)
{
  constexpr int    THE_NB = 40000;
  std::string      aText  = THE_HEAD;
  std::vector<int> aLost;
  for (int aNumber = 1; aNumber <= THE_NB; ++aNumber)
  {
    if (aNumber % 1111 == 0)
    {
      aLost.push_back(aNumber);
      aText += "#" + std::to_string(aNumber) + "=VERTEX_POINT('',#"
               + std::to_string(THE_NB + aNumber) + ");\n";
      continue;
    }
    aText += pointRecord(aNumber, "");
  }
  aText += THE_TAIL;
  STEPControl_Reader                    aReader;
  const occ::handle<StepData_StepModel> aModel = readText(aReader, aText);
  ASSERT_EQ(aModel->NbEntities(), THE_NB);
  const occ::handle<Interface_Check> aCheck = aModel->GlobalCheck();
  size_t                             aTold  = 0;
  for (int aFail = 1; aFail <= aCheck->NbFails(); ++aFail)
  {
    const std::string aSaid = aCheck->CFail(aFail);
    if (aSaid.find("Unresolved Reference") == std::string::npos)
    {
      continue;
    }
    ASSERT_LT(aTold, aLost.size());
    const std::string anExpected = "Unresolved Reference, Ent.Id.#" + std::to_string(aLost[aTold])
                                   + " Param.n0 2 (Id.#" + std::to_string(THE_NB + aLost[aTold])
                                   + ")";
    EXPECT_EQ(aSaid, anExpected);
    ++aTold;
  }
  EXPECT_EQ(aTold, aLost.size());
}

// An identifier past the integers wraps to a negative number, the mark of a sub-list. Its record is
// told and passed over, a reference to it is told as lost, and the rest of the file is read.
TEST(STEPControl_ParallelReadTest, AnIdentifierPastTheIntegersIsToldAndPassedOver)
{
  constexpr int THE_NB      = 20000;
  constexpr int THE_NB_PAST = THE_NB / 4000;
  std::string   aText       = THE_HEAD;
  for (int aNumber = 1; aNumber <= THE_NB; ++aNumber)
  {
    aText += aNumber % 4000 == 0 ? "#3000000000=CARTESIAN_POINT('',(0.,0.,0.));\n"
                                 : pointRecord(aNumber, "");
  }
  aText += "#" + std::to_string(THE_NB + 1) + "=VERTEX_POINT('',#3000000000);\n";
  aText += THE_TAIL;
  STEPControl_Reader                    aReader;
  const occ::handle<StepData_StepModel> aModel = readText(aReader, aText);
  EXPECT_EQ(aModel->NbEntities(), THE_NB - THE_NB_PAST + 1);
  const occ::handle<Interface_Check> aCheck  = aModel->GlobalCheck();
  int                                aNbPast = 0;
  int                                aNbLost = 0;
  for (int aFail = 1; aFail <= aCheck->NbFails(); ++aFail)
  {
    const std::string aSaid = aCheck->CFail(aFail);
    aNbPast += aSaid.find("Identifier out of range") != std::string::npos ? 1 : 0;
    aNbLost += aSaid.find("Unresolved Reference") != std::string::npos ? 1 : 0;
  }
  EXPECT_EQ(aNbPast, THE_NB_PAST);
  EXPECT_EQ(aNbLost, 1);
}

// The parts of an entity of several types stand in records without an identifier of their own: they
// are chained whichever records a portion ends between.
TEST(STEPControl_ParallelReadTest, EntitiesOfSeveralTypesAreWholeInEveryPortion)
{
  constexpr int THE_NB = 12000;
  std::string   aText  = THE_HEAD;
  for (int aNumber = 1; aNumber <= THE_NB; ++aNumber)
  {
    aText +=
      "#" + std::to_string(aNumber) + "=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n";
  }
  aText += THE_TAIL;
  STEPControl_Reader                    aReader;
  const occ::handle<StepData_StepModel> aModel = readText(aReader, aText);
  ASSERT_EQ(aModel->NbEntities(), THE_NB);
  EXPECT_EQ(aModel->GlobalCheck()->NbWarnings(), 0);
  for (int aNumber = 1; aNumber <= THE_NB; ++aNumber)
  {
    const occ::handle<StepBasic_SiUnitAndLengthUnit> aUnit =
      occ::down_cast<StepBasic_SiUnitAndLengthUnit>(aModel->Value(aNumber));
    ASSERT_FALSE(aUnit.IsNull()) << "entity " << aNumber;
    ASSERT_TRUE(aUnit->HasPrefix()) << "entity " << aNumber;
    ASSERT_EQ(aModel->IdentLabel(aUnit), aNumber);
  }
}

// The checks of edges and bounds ask what an entity shares, each on a thread of its own, and the
// table of the types met is empty when they start: every answer is the one a single thread gets.
TEST(STEPControl_ParallelReadTest, SharedEntitiesAreAskedByManyThreadsAtOnce)
{
  STEPControl_Reader                    aReader;
  const occ::handle<StepData_StepModel> aModel = readText(aReader, boxesFile(2));
  const Interface_Graph&                aGraph = aReader.WS()->Graph();
  const int                             aNb    = aModel->NbEntities();
  std::vector<int>                      anExpected(aNb + 1, 0);
  for (int aNum = 1; aNum <= aNb; ++aNum)
  {
    anExpected[aNum] = aGraph.Shareds(aModel->Value(aNum)).NbEntities();
  }
  EXPECT_GT(*std::max_element(anExpected.begin(), anExpected.end()), 2);

  for (int aRound = 0; aRound < 200; ++aRound)
  {
    aModel->GTool()->ClearEntities();
    std::atomic<int> aNbWrong{0};
    OSD_Parallel::For(1, aNb + 1, [&](const int theNum) {
      if (aGraph.Shareds(aModel->Value(theNum)).NbEntities() != anExpected[theNum])
      {
        ++aNbWrong;
      }
    });
    ASSERT_EQ(aNbWrong, 0) << "round " << aRound;
  }
}

// The entities of several kinds are found with their descendants, in the order of the model.
TEST(STEPControl_ParallelReadTest, EntitiesOfAKindAreFoundInTheOrderOfTheModel)
{
  for (const int aNb : {0, 3, 4096, 30000})
  {
    std::string      aText = THE_HEAD;
    std::vector<int> anExpected;
    for (int aNumber = 1; aNumber <= aNb; ++aNumber)
    {
      if (aNumber % 7 == 0)
      {
        anExpected.push_back(aNumber);
        aText += "#" + std::to_string(aNumber) + "=VERTEX_POINT('',#1);\n";
      }
      else if (aNumber % 1000 == 3)
      {
        anExpected.push_back(aNumber);
        aText += "#" + std::to_string(aNumber) + "=POLYLINE('',(#1,#2));\n";
      }
      else
      {
        aText += pointRecord(aNumber, "");
      }
    }
    aText += THE_TAIL;
    STEPControl_Reader                    aReader;
    const occ::handle<StepData_StepModel> aModel = readText(aReader, aText);
    ASSERT_EQ(aModel->NbEntities(), aNb);
    // a polyline is a curve: a kind is asked by its ancestor
    EXPECT_EQ(aModel->NumbersOfKinds(
                {STANDARD_TYPE(StepShape_VertexPoint), STANDARD_TYPE(StepGeom_BoundedCurve)}),
              anExpected)
      << aNb << " entities";
  }
}
