// EngineeringStudio 0048: see the header.
#include <BRepClass3d_CutRules.hxx>

#include <atomic>
#include <chrono>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <mutex>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace
{
const char* const THE_NAMES[8] = {"",
                                  "outline of merged faces",
                                  "edge that is only a point",
                                  "point inside a face",
                                  "direction along an edge",
                                  "curve on a face",
                                  "samples on a face",
                                  "finer pieces of an edge and a face"};

thread_local BRepClass3d_CutRules::Value tValue    = {0., 0};
thread_local int                         tDoing[8] = {0, 0, 0, 0, 0, 0, 0, 0};
thread_local long long                   tLooks    = 0;

double now()
{
  return std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
}

int tid()
{
  return (int)(std::hash<std::thread::id>{}(std::this_thread::get_id()) % 100000);
}

std::FILE* log()
{
  static std::FILE* f = [] {
    const char* p = std::getenv("ES_DBG_CUT");
    return p != nullptr && *p != 0 ? std::fopen(p, "a") : (std::FILE*)nullptr;
  }();
  return f;
}

struct Total
{
  std::atomic<long long> Calls{0}, NewLooks{0}, OldLooks{0}, NewNs{0}, OldNs{0}, Different{0};
};

Total                  THE_TOTALS[8];
std::atomic<long long> THE_CALLS{0}, THE_SAID{0};

struct StageTotal
{
  long long Times   = 0;
  double    Seconds = 0.;
};

std::mutex THE_LOCK;
std::map<std::string, std::vector<std::pair<std::string, StageTotal>>>
                                  THE_STAGES; // by work, its stages in the order they come
std::map<std::string, StageTotal> THE_WORKS;

bool leftOut(int theRule)
{
  static const std::string aList = [] {
    const char* p = std::getenv("ES_CUT_LEAVE_OUT");
    return std::string(",") + (p != nullptr ? p : "") + ",";
  }();
  return aList.find("," + std::to_string(theRule) + ",") != std::string::npos;
}

// The totals, said again only once there is a fiftieth more to say (a matter of the log's length
// alone): a reading makes thousands of cuts, and each would say them.
void sayTotals()
{
  std::FILE* const f      = log();
  const long long  aCalls = THE_CALLS.load();
  long long        aSaid  = THE_SAID.load();
  if (f == nullptr || aCalls == aSaid || aCalls - aSaid < aSaid / 50
      || !THE_SAID.compare_exchange_strong(aSaid, aCalls))
  {
    return; // a fiftieth more than last time
  }
  std::string aLine;
  char        aText[256];
  for (int i = 1; i <= 7; ++i)
  {
    const Total& t = THE_TOTALS[i];
    if (t.Calls.load() == 0)
    {
      continue;
    }
    std::snprintf(aText,
                  sizeof aText,
                  "; C%d %lld times, %lld looks %.3f s (before %lld, %.3f s), different %lld",
                  i,
                  t.Calls.load(),
                  t.NewLooks.load(),
                  (double)t.NewNs.load() * 1e-9,
                  t.OldLooks.load(),
                  (double)t.OldNs.load() * 1e-9,
                  t.Different.load());
    aLine += aText;
  }
  std::fprintf(f, "%.3f tid %d TOTALS so far%s\n", now(), tid(), aLine.c_str());
  {
    const std::lock_guard<std::mutex> aGuard(THE_LOCK);
    for (const auto& aWork : THE_WORKS)
    {
      aLine.clear();
      const auto aStages = THE_STAGES.find(aWork.first);
      if (aStages != THE_STAGES.end())
      {
        for (const auto& s : aStages->second)
        {
          std::snprintf(aText, sizeof aText, "; %s %.3f s", s.first.c_str(), s.second.Seconds);
          aLine += aText;
        }
      }
      std::fprintf(f,
                   "%.3f tid %d STAGES so far of %s: %lld times, %.3f s%s\n",
                   now(),
                   tid(),
                   aWork.first.c_str(),
                   aWork.second.Times,
                   aWork.second.Seconds,
                   aLine.c_str());
    }
  }
  std::fflush(f);
}
} // namespace

extern "C" void BRepClass3d_SetCutRules(double thePrecisionMm, int theMode)
{
  const bool wasOn = tValue.Mode != 0;
  tValue.P         = thePrecisionMm > 0 ? thePrecisionMm : 0.;
  tValue.Mode      = tValue.P > 0 && theMode >= 1 && theMode <= 3 ? theMode : 0;
  if (wasOn && tValue.Mode == 0)
  {
    sayTotals();
  }
}

BRepClass3d_CutRules::Value BRepClass3d_CutRules::Current()
{
  return tValue;
}

void BRepClass3d_CutRules::Set(const Value& theValue)
{
  tValue = theValue;
}

int BRepClass3d_CutRules::Way(int theRule)
{
  if (tValue.Mode == 0 || leftOut(theRule))
  {
    return Off;
  }
  if (theRule == InsideFace)
  {
    return tValue.Mode == Condition ? (int)Off : (int)Compare;
  }
  return tValue.Mode;
}

BRepClass3d_CutRules::Doing::Doing(int theRule, int theWay)
    : myRule(theRule),
      myBefore(tDoing[theRule]),
      myLooks(tLooks)
{
  tDoing[theRule] = theWay;
  tLooks          = 0;
}

BRepClass3d_CutRules::Doing::~Doing()
{
  tDoing[myRule] = myBefore;
  tLooks         = myLooks;
}

int BRepClass3d_CutRules::Doing::Now(int theRule)
{
  return tDoing[theRule];
}

void BRepClass3d_CutRules::Doing::Look(int theNumber)
{
  tLooks += theNumber;
}

long long BRepClass3d_CutRules::Doing::Looks()
{
  return tLooks;
}

BRepClass3d_CutRules::Record::Record(int theRule)
    : NewLooks(0),
      OldLooks(0),
      myRule(theRule),
      myStart(now()),
      myNew(0.),
      myOld(0.)
{
}

void BRepClass3d_CutRules::Record::NewDone()
{
  const double t = now();
  myNew += t - myStart;
  myStart = t;
}

void BRepClass3d_CutRules::Record::OldDone()
{
  const double t = now();
  myOld += t - myStart;
  myStart = t;
}

bool BRepClass3d_CutRules::Record::Said()
{
  return log() != nullptr;
}

void BRepClass3d_CutRules::Record::Count(bool theSame)
{
  Total& t = THE_TOTALS[myRule];
  ++t.Calls;
  t.NewLooks += NewLooks;
  t.OldLooks += OldLooks;
  t.NewNs += (long long)(myNew * 1e9);
  t.OldNs += (long long)(myOld * 1e9);
  if (!theSame)
  {
    ++t.Different;
  }
  ++THE_CALLS;
}

void BRepClass3d_CutRules::Record::Say(bool theSame, const char* theFormat, ...)
{
  Count(theSame);
  std::FILE* const f = log();
  if (f == nullptr)
  {
    return;
  }
  char    aText[768];
  va_list anArgs;
  va_start(anArgs, theFormat);
  std::vsnprintf(aText, sizeof aText, theFormat, anArgs);
  va_end(anArgs);
  const int aWay = Way(myRule);
  if (aWay == Condition)
  {
    std::fprintf(f,
                 "%.3f tid %d C%d %s: %s - %lld look(s), %.3f ms\n",
                 now(),
                 tid(),
                 myRule,
                 THE_NAMES[myRule],
                 aText,
                 NewLooks,
                 myNew * 1e3);
  }
  else
  {
    std::fprintf(
      f,
      "%.3f tid %d C%d %s: %s - %s: %lld look(s), %.3f ms; before %lld, %.3f ms; the %s used\n",
      now(),
      tid(),
      myRule,
      THE_NAMES[myRule],
      aText,
      theSame ? "THE SAME" : "DIFFERENT",
      NewLooks,
      myNew * 1e3,
      OldLooks,
      myOld * 1e3,
      aWay == Beside ? "condition's" : "old one");
  }
  std::fflush(f);
}

struct BRepClass3d_CutRules::Stages::Data
{
  std::string                                 Work, Note;
  double                                      Start, Last;
  std::vector<std::pair<std::string, double>> Times;
};

BRepClass3d_CutRules::Stages::Stages(const char* theWork)
    : myData(nullptr)
{
  if (tValue.Mode == 0 || log() == nullptr)
  {
    return;
  }
  myData        = new Data();
  myData->Work  = theWork;
  myData->Start = myData->Last = now();
}

void BRepClass3d_CutRules::Stages::Done(const char* theStage)
{
  if (myData == nullptr)
  {
    return;
  }
  const double t = now();
  myData->Times.push_back({theStage, t - myData->Last});
  myData->Last = t;
}

void BRepClass3d_CutRules::Stages::Note(const char* theFormat, ...)
{
  if (myData == nullptr)
  {
    return;
  }
  char    aText[256];
  va_list anArgs;
  va_start(anArgs, theFormat);
  std::vsnprintf(aText, sizeof aText, theFormat, anArgs);
  va_end(anArgs);
  myData->Note = aText;
}

BRepClass3d_CutRules::Stages::~Stages()
{
  if (myData == nullptr)
  {
    return;
  }
  const double aWhole = now() - myData->Start;
  std::string  aLine;
  char         aText[128];
  {
    const std::lock_guard<std::mutex> aGuard(THE_LOCK);
    StageTotal&                       w = THE_WORKS[myData->Work];
    ++w.Times;
    w.Seconds += aWhole;
    auto& aStages = THE_STAGES[myData->Work];
    for (const auto& s : myData->Times)
    {
      auto it = aStages.begin();
      while (it != aStages.end() && it->first != s.first)
      {
        ++it;
      }
      if (it == aStages.end())
      {
        it = aStages.insert(aStages.end(), {s.first, StageTotal()});
      }
      ++it->second.Times;
      it->second.Seconds += s.second;
      std::snprintf(aText, sizeof aText, "; %s %.3f", s.first.c_str(), s.second * 1e3);
      aLine += aText;
    }
  }
  ++THE_CALLS;
  if (std::FILE* const f = log())
  {
    std::fprintf(f,
                 "%.3f tid %d STAGES %s: %.3f ms%s%s%s\n",
                 now(),
                 tid(),
                 myData->Work.c_str(),
                 aWhole * 1e3,
                 aLine.c_str(),
                 myData->Note.empty() ? "" : " - ",
                 myData->Note.c_str());
    std::fflush(f);
  }
  delete myData;
}

extern "C" void* BRepClass3d_CutStagesBegin(const char* theWork)
{
  return new BRepClass3d_CutRules::Stages(theWork);
}

extern "C" void BRepClass3d_CutStagesDone(void* theStages, const char* theStage)
{
  if (theStages != nullptr)
  {
    static_cast<BRepClass3d_CutRules::Stages*>(theStages)->Done(theStage);
  }
}

extern "C" void BRepClass3d_CutStagesEnd(void* theStages, const char* theNote)
{
  if (theStages == nullptr)
  {
    return;
  }
  if (theNote != nullptr && *theNote != 0)
  {
    static_cast<BRepClass3d_CutRules::Stages*>(theStages)->Note("%s", theNote);
  }
  delete static_cast<BRepClass3d_CutRules::Stages*>(theStages);
}
