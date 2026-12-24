// Created on: 1991-08-30
// Created by: Christian CAILLET
// Copyright (c) 1991-1999 Matra Datavision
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

#include <StepFile_Read.hxx>

#include <StepFile_ReadData.hxx>

#include <Interface_Check.hxx>
#include <Interface_InterfaceError.hxx>
#include <Interface_ParamType.hxx>
#include <Interface_Protocol.hxx>

#include <StepData_FileRecognizer.hxx>
#include <StepData_Protocol.hxx>
#include <StepData_StepModel.hxx>
#include <StepData_StepReaderData.hxx>
#include <StepData_StepReaderTool.hxx>

#include <Standard_ErrorHandler.hxx>
#include <Standard_Failure.hxx>

#include <Message.hxx>
#include <Message_Messenger.hxx>

#include <OSD_FileSystem.hxx>
#include <OSD_Parallel.hxx>
#include <OSD_Timer.hxx>

#include "step.tab.hxx"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdio>
#include <istream>
#include <memory>
#include <mutex>
#include <string>
#include <string_view>
#include <vector>

#ifdef OCCT_DEBUG
  #define CHRONOMESURE
#endif

namespace
{
static std::mutex& GetGlobalReadMutex()
{
  static std::mutex THE_GLOBAL_READ_MUTEX;
  return THE_GLOBAL_READ_MUTEX;
}
} // namespace

void StepFile_Interrupt(const char* theErrorMessage, const bool theIsFail)
{
  if (theErrorMessage == nullptr)
  {
    return;
  }

  Message_Messenger::StreamBuffer sout = theIsFail ? Message::SendFail() : Message::SendTrace();
  sout << "**** ERR StepFile : " << theErrorMessage << "    ****" << '\n';
}

namespace
{
//! The least text worth a parser of its own, bytes: laying one out costs far less than reading
//! this.
constexpr size_t THE_LEAST_PART = size_t(4) << 20;

//! What is put before a part that starts inside the data section, and after one that ends inside
//! it, for the parser to read the part as a file.
constexpr std::string_view THE_PART_HEAD = "ISO-10303-21;HEADER;ENDSEC;DATA;\n";
constexpr std::string_view THE_PART_TAIL = "\nENDSEC;END-ISO-10303-21;\n";

//! What is taken between two asks whether to stop from a stream whose length is known, bytes: a
//! tenth of a second of a disk of 160 MB/s. A stream that cannot tell its length is taken by
//! THE_TEXT_PIECE.
constexpr size_t THE_STREAM_PIECE = size_t(16) << 20;

//! What is parsed, or looked through for the cuts, between two asks whether to stop, bytes: a
//! quarter of the least part.
constexpr size_t THE_TEXT_PIECE = size_t(1) << 20;

//! How many records are gone through between two asks whether to stop.
constexpr int THE_ASK_EVERY = 4096;

//! What StepFile_Read returns when it was stopped.
constexpr int THE_STOPPED = 2;

//! Texts read one after another as one stream, where they lie. A break of the progress ends the
//! stream: whoever parses it asks the progress once more, for the end is then no end of the file.
class TextsBuffer : public std::streambuf
{
public:
  TextsBuffer(const std::array<std::string_view, 3>& theTexts,
              const Message_ProgressRange&           theProgress)
      : myTexts(theTexts),
        myProgress(theProgress)
  {
  }

protected:
  int_type underflow() override
  {
    while (gptr() == egptr())
    {
      if (myNext == myTexts.size() || myProgress.UserBreak())
      {
        return traits_type::eof();
      }
      std::string_view& aText  = myTexts[myNext];
      const size_t      aPiece = std::min(aText.size(), THE_TEXT_PIECE);
      char*             aFirst = const_cast<char*>(aText.data());
      setg(aFirst, aFirst, aFirst + aPiece);
      aText.remove_prefix(aPiece);
      if (aText.empty())
      {
        ++myNext;
      }
    }
    return traits_type::to_int_type(*gptr());
  }

private:
  std::array<std::string_view, 3> myTexts; //!< what of each text is not handed out yet
  const Message_ProgressRange&    myProgress;
  size_t                          myNext = 0;
};

//! Where the text of a STEP file may be cut for its parts to be read apart: after the ';' of an
//! entity of the data section followed by the label of the next one, about every thePart bytes.
//! Quotes and comments are passed over as the scanner passes them over. Empty for a text with a
//! scope, whose entities stand inside one another, or with a quote or a comment not closed, and on
//! a break of theProgress.
std::vector<size_t> findCuts(const std::string_view       theText,
                             const size_t                 thePart,
                             const Message_ProgressRange& theProgress)
{
  std::vector<size_t> aCuts;
  const size_t        aSize    = theText.size();
  size_t              aNextCut = thePart;
  size_t              aNextAsk = THE_TEXT_PIECE;
  bool                isInData = false;
  // what the scanner lets stand between the quote that closes a text and what follows it
  const auto skipBlank = [&](size_t thePos) {
    while (thePos < aSize
           && (theText[thePos] == ' ' || theText[thePos] == '"' || theText[thePos] == '\n'
               || theText[thePos] == '\r'))
    {
      ++thePos;
    }
    return thePos;
  };
  for (size_t aPos = 0; aPos < aSize; ++aPos)
  {
    switch (theText[aPos])
    {
      case '\'': {
        // a text ends at the quote followed by a comma or a closing parenthesis
        for (;;)
        {
          aPos = theText.find('\'', aPos + 1);
          if (aPos == std::string_view::npos)
          {
            return {};
          }
          const size_t anAfter = skipBlank(aPos + 1);
          if (anAfter < aSize && (theText[anAfter] == ',' || theText[anAfter] == ')'))
          {
            break;
          }
        }
        break;
      }
      case '/': {
        if (aPos + 1 < aSize && theText[aPos + 1] == '*')
        {
          aPos = theText.find("*/", aPos + 2);
          if (aPos == std::string_view::npos)
          {
            return {};
          }
          ++aPos;
        }
        break;
      }
      case '&':
        return {};
      case ';': {
        if (aPos >= aNextAsk)
        {
          if (theProgress.UserBreak())
          {
            return {};
          }
          aNextAsk = aPos + THE_TEXT_PIECE;
        }
        // the scanner reads nothing past the end of the exchange: another file may stand there
        if (aPos >= 16 && theText.substr(aPos - 16, 16) == "END-ISO-10303-21")
        {
          return aCuts;
        }
        if (!isInData)
        {
          isInData = aPos >= 4 && theText.substr(aPos - 4, 4) == "DATA";
        }
        else if (aPos >= aNextCut)
        {
          const size_t anAfter = skipBlank(aPos + 1);
          if (anAfter < aSize && theText[anAfter] == '#')
          {
            aCuts.push_back(aPos + 1);
            aNextCut = aPos + 1 + thePart;
          }
        }
        break;
      }
      default:
        break;
    }
  }
  return aCuts;
}

//! The parser of a part. It says nothing of an error: the text is then read whole, and the error is
//! told there by its line in the file.
class PartParser : public step::parser
{
public:
  explicit PartParser(step::scanner* theScanner)
      : step::parser(theScanner)
  {
  }

  void error(const std::string&) override { myHasError = true; }

  //! Whether any error was met, one the grammar went on after included.
  bool HasError() const { return myHasError; }

private:
  bool myHasError = false;
};

//! Reads theText by several parsers side by side, each its own part, into theParts. False, and
//! nothing read, when the text is too short to be worth it, cannot be cut, or any part has an
//! error: such a text is read whole, so an error is told by its line. False on a break of
//! theProgress as well.
bool readInParts(const std::string_view                           theText,
                 std::vector<std::unique_ptr<StepFile_ReadData>>& theParts,
                 const Message_ProgressRange&                     theProgress)
{
  const size_t aLanes = static_cast<size_t>(std::max(OSD_Parallel::NbLogicalProcessors(), 1));
  const size_t aPart  = std::max(theText.size() / aLanes + 1, THE_LEAST_PART);
  if (aLanes < 2 || theText.size() < 2 * THE_LEAST_PART)
  {
    return false;
  }
  std::vector<size_t> aBounds = findCuts(theText, aPart, theProgress);
  if (aBounds.empty())
  {
    return false;
  }
  aBounds.insert(aBounds.begin(), 0);
  aBounds.push_back(theText.size());
  const int aNbParts = static_cast<int>(aBounds.size()) - 1;
  theParts.clear();
  for (int anIndex = 0; anIndex < aNbParts; ++anIndex)
  {
    theParts.push_back(std::make_unique<StepFile_ReadData>());
  }
  std::atomic<bool> isFailed{false};
  OSD_Parallel::For(0, aNbParts, [&](const int theIndex) {
    if (isFailed || theProgress.UserBreak())
    {
      return;
    }
    try
    {
      OCC_CATCH_SIGNALS
      const bool  isFirst = theIndex == 0;
      const bool  isLast  = theIndex + 1 == aNbParts;
      TextsBuffer aBuffer(
        {isFirst ? std::string_view() : THE_PART_HEAD,
         theText.substr(aBounds[theIndex], aBounds[theIndex + 1] - aBounds[theIndex]),
         isLast ? std::string_view() : THE_PART_TAIL},
        theProgress);
      std::istream  aStream(&aBuffer);
      step::scanner aScanner(theParts[theIndex].get(), &aStream);
      aScanner.yyrestart(&aStream);
      PartParser aParser(&aScanner);
      if (aParser.parse() != 0 || aParser.HasError()
          || theParts[theIndex]->GetLastError() != nullptr)
      {
        isFailed = true;
      }
    }
    catch (Standard_Failure const&)
    {
      isFailed = true;
    }
  });
  if (isFailed || theProgress.UserBreak())
  {
    theParts.clear();
    return false;
  }
  return true;
}

//! Fills theRecords with what theParts have read, each part by a thread of its own. False on a
//! break of theProgress.
bool fillRecords(const std::vector<std::unique_ptr<StepFile_ReadData>>& theParts,
                 std::vector<StepData_StepReaderData::RecordPortion>&   thePortions,
                 StepData_StepReaderData&                               theRecords,
                 const Message_ProgressRange&                           theProgress)
{
  const int aNbParts = static_cast<int>(theParts.size());
  theRecords.StartPortions();
  OSD_Parallel::For(
    0,
    aNbParts,
    [&](const int theIndex) {
      StepFile_ReadData&                      aPart    = *theParts[theIndex];
      StepData_StepReaderData::RecordPortion& aPortion = thePortions[theIndex];
      for (int aNum = aPortion.FirstRecord; aNum <= aPortion.LastRecord; ++aNum)
      {
        if (aNum % THE_ASK_EVERY == 0 && theProgress.UserBreak())
        {
          return;
        }
        int   aNbArgs = 0;
        char* anIdent = nullptr;
        char* aType   = nullptr;
        aPart.GetRecordDescription(&anIdent, &aType, &aNbArgs);
        theRecords.SetRecord(aPortion, aNum, anIdent, aType);
        Interface_ParamType anArgType = Interface_ParamMisc;
        char*               aValue    = nullptr;
        while (aPart.GetArgDescription(&anArgType, &aValue))
        {
          theRecords.AddStepParam(aPortion, aValue, anArgType);
        }
        theRecords.EndRecord(aPortion, aNum);
        aPart.NextRecord();
      }
    },
    aNbParts < 2);
  if (theProgress.UserBreak())
  {
    return false;
  }
  theRecords.JoinPortions(thePortions);
  return true;
}

//! What is left of theStream, from where it stands. A break of theProgress leaves the rest unread.
std::string readRest(std::istream& theStream, const Message_ProgressRange& theProgress)
{
  std::string          aText;
  const std::streampos aStart = theStream.tellg();
  if (aStart != std::streampos(-1) && theStream.seekg(0, std::ios::end))
  {
    const std::streamoff aSize = theStream.tellg() - aStart;
    theStream.seekg(aStart);
    aText.resize(static_cast<size_t>(std::max<std::streamoff>(aSize, 0)));
    size_t aDone = 0;
    while (aDone < aText.size() && theStream.good() && !theProgress.UserBreak())
    {
      const size_t aPiece = std::min(aText.size() - aDone, THE_STREAM_PIECE);
      theStream.read(aText.data() + aDone, static_cast<std::streamsize>(aPiece));
      aDone += static_cast<size_t>(theStream.gcount());
    }
    aText.resize(aDone);
    return aText;
  }
  theStream.clear();
  while (theStream.good() && !theProgress.UserBreak())
  {
    const size_t aDone = aText.size();
    aText.resize(aDone + THE_TEXT_PIECE);
    theStream.read(aText.data() + aDone, static_cast<std::streamsize>(THE_TEXT_PIECE));
    aText.resize(aDone + static_cast<size_t>(theStream.gcount()));
  }
  return aText;
}

//! Lets go of what a stopped reading made: the entities of the records side by side, for one thread
//! holds a file of hundreds of megabytes up, then what of them the model took. Returns the status
//! of a stopped reading.
int letGo(StepData_StepReaderData& theRecords, StepData_StepModel& theModel)
{
  const int aNbRecords  = theRecords.NbRecords();
  const int aNbPortions = (aNbRecords + THE_ASK_EVERY - 1) / THE_ASK_EVERY;
  OSD_Parallel::For(
    0,
    aNbPortions,
    [&](const int thePortion) {
      const int aLast = std::min((thePortion + 1) * THE_ASK_EVERY, aNbRecords);
      for (int aNum = thePortion * THE_ASK_EVERY + 1; aNum <= aLast; ++aNum)
      {
        theRecords.BindEntity(aNum, occ::handle<Standard_Transient>());
      }
    },
    aNbPortions < 2);
  theModel.Clear();
  return THE_STOPPED;
}
} // namespace

static int StepFile_Read(const char*                                 theName,
                         std::istream*                               theIStream,
                         const occ::handle<StepData_StepModel>&      theStepModel,
                         const occ::handle<StepData_Protocol>&       theProtocol,
                         const occ::handle<StepData_FileRecognizer>& theRecogHeader,
                         const occ::handle<StepData_FileRecognizer>& theRecogData,
                         const Message_ProgressRange&                theProgress)
{
  // if stream is not provided, open file stream here
  std::istream*                 aStreamPtr = theIStream;
  std::shared_ptr<std::istream> aFileStream;
  if (aStreamPtr == nullptr)
  {
    const occ::handle<OSD_FileSystem>& aFileSystem = OSD_FileSystem::DefaultFileSystem();
    aFileStream = aFileSystem->OpenIStream(theName, std::ios::in | std::ios::binary);
    aStreamPtr  = aFileStream.get();
  }
  if (aStreamPtr == nullptr || aStreamPtr->fail())
  {
    return -1;
  }

#ifdef CHRONOMESURE
  OSD_Timer c;
  c.Reset();
  c.Start();
#endif

  Message_Messenger::StreamBuffer sout = Message::SendTrace();
  sout << "      ...    Step File Reading : '" << theName << "'";

  std::vector<std::unique_ptr<StepFile_ReadData>> aParts;
  try
  {
    OCC_CATCH_SIGNALS
    const std::string aText = readRest(*aStreamPtr, theProgress);
    if (!readInParts(aText, aParts, theProgress))
    {
      if (theProgress.UserBreak())
      {
        return THE_STOPPED;
      }
      aParts.push_back(std::make_unique<StepFile_ReadData>());
      TextsBuffer   aBuffer({std::string_view(aText), std::string_view(), std::string_view()},
                            theProgress);
      std::istream  aWhole(&aBuffer);
      step::scanner aScanner(aParts.front().get(), &aWhole);
      aScanner.yyrestart(&aWhole);
      step::parser aParser(&aScanner);
      const int    aParsed = aParser.parse();
      if (theProgress.UserBreak())
      {
        return THE_STOPPED;
      }
      if (aParsed != 0)
      {
        StepFile_Interrupt(aParts.front()->GetLastError(), true);
        return 1;
      }
    }
  }
  catch (Standard_Failure const& anException)
  {
    Message::SendFail() << " ...  Exception Raised while reading Step File : '" << theName << "':\n"
                        << anException << "    ...";
    return 1;
  }
#ifdef CHRONOMESURE
  c.Show(sout);
#endif

  sout << "      ...    STEP File   Read    ...\n";

  std::lock_guard<std::mutex> aLock(GetGlobalReadMutex());

  int                                                 nbhead = 0, nbrec = 0, nbpar = 0;
  std::vector<StepData_StepReaderData::RecordPortion> aPortions(aParts.size());
  for (size_t aPart = 0; aPart < aParts.size(); ++aPart)
  {
    int aNbHead = 0, aNbRec = 0, aNbPar = 0;
    aParts[aPart]->GetFileNbR(&aNbHead, &aNbRec, &aNbPar); // renvoi par lex/yacc
    aPortions[aPart].FirstRecord = nbrec + 1;
    aPortions[aPart].LastRecord  = nbrec + aNbRec;
    aPortions[aPart].LastParam   = nbpar;
    nbhead += aNbHead;
    nbrec += aNbRec;
    nbpar += aNbPar;
  }
  occ::handle<StepData_StepReaderData> undirec =
    // clang-format off
    new StepData_StepReaderData(nbhead,nbrec,nbpar, theStepModel->SourceCodePage());  // creation tableau de records
  // clang-format on
  if (!fillRecords(aParts, aPortions, *undirec, theProgress))
  {
    return THE_STOPPED;
  }

  aParts.front()->ErrorHandle(undirec->GlobalCheck());
  int anFailsCount = undirec->GlobalCheck()->NbFails();
  if (anFailsCount > 0)
  {
    Message::SendInfo() << "**** ERR StepFile : Incorrect Syntax : Fails Count : " << anFailsCount
                        << " ****";
  }

  OSD_Parallel::For(0, static_cast<int>(aParts.size()), [&aParts](const int theIndex) {
    aParts[theIndex]->ClearRecorder(1);
  });

  sout << "      ... Step File loaded  ...\n";
  sout << "   " << undirec->NbRecords() << " records (entities,sub-lists,scopes), " << nbpar
       << " parameters";

#ifdef CHRONOMESURE
  c.Show(sout);
#endif

  //   Analyse : par StepReaderTool

  StepData_StepReaderTool readtool(undirec, theProtocol);
  readtool.SetErrorHandle(true);

  readtool.PrepareHeader(theRecogHeader); // Header. reco nul -> pour Protocol
  // Data.   reco nul -> pour Protocol
  if (!readtool.Prepare(theRecogData, true, theProgress))
  {
    return letGo(*undirec, *theStepModel);
  }

  sout << "      ... Parameters prepared ...\n";

#ifdef CHRONOMESURE
  c.Show(sout);
#endif

  if (!readtool.LoadModel(theStepModel, theProgress))
  {
    return letGo(*undirec, *theStepModel);
  }
  if (theStepModel->Protocol().IsNull())
  {
    theStepModel->SetProtocol(theProtocol);
  }
  aParts.clear();
  anFailsCount = undirec->GlobalCheck()->NbFails() - anFailsCount;
  if (anFailsCount > 0)
  {
    Message::SendInfo() << "*** ERR StepReaderData : Unresolved Reference : Fails Count : "
                        << anFailsCount << " ***";
  }

  readtool.Clear();
  undirec.Nullify();

  sout << "      ...   Objects analysed  ...\n";
  int n = theStepModel->NbEntities();
  sout << "  STEP Loading done : " << n << " Entities";

#ifdef CHRONOMESURE
  c.Show(sout);
#endif

  return 0;
}

int StepFile_Read(const char*                            theName,
                  std::istream*                          theIStream,
                  const occ::handle<StepData_StepModel>& theStepModel,
                  const occ::handle<StepData_Protocol>&  theProtocol,
                  const Message_ProgressRange&           theProgress)
{
  occ::handle<StepData_FileRecognizer> aNulRecog;
  return StepFile_Read(theName,
                       theIStream,
                       theStepModel,
                       theProtocol,
                       aNulRecog,
                       aNulRecog,
                       theProgress);
}
