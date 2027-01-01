// EngineeringStudio 0037: see the header.
#include <IntTools_ReadingRules.hxx>

#include <GeomAbs_CurveType.hxx>
#include <Precision.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec2d.hxx>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <string>
#include <thread>

namespace
{
const char* const THE_NAMES[10] = {"",
                                   "same edge or on the face",
                                   "nearest place of two edges",
                                   "tolerance of edges lying together",
                                   "where an edge leaves a face",
                                   "curve inside the face's limits",
                                   "closed section circle on both faces",
                                   "point inside a face",
                                   "moved off a border",
                                   "edges narrowed down to their meeting"};

thread_local IntTools_ReadingRules::Value tValue = {0., 0, {0., 0}, {0., 0}};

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
    const char* p = std::getenv("ES_DBG_JOIN");
    return p != nullptr && *p != 0 ? std::fopen(p, "a") : (std::FILE*)nullptr;
  }();
  return f;
}

// every place's calls, looks, time and disagreements since the process began: the joins of one
// reading run on several threads
struct Total
{
  std::atomic<long long> Calls{0}, NewLooks{0}, OldLooks{0}, NewNs{0}, OldNs{0}, Different{0};
};

Total                  THE_TOTALS[10];
std::atomic<long long> THE_CALLS{0}, THE_SAID{0};

bool leftOut(int theRule)
{
  static const std::string aList = [] {
    const char* p = std::getenv("ES_JOIN_LEAVE_OUT");
    return std::string(",") + (p != nullptr ? p : "") + ",";
  }();
  return aList.find("," + std::to_string(theRule) + ",") != std::string::npos;
}

void sayTotals()
{
  std::FILE* const f      = log();
  const long long  aCalls = THE_CALLS.load();
  if (f == nullptr || aCalls == 0 || THE_SAID.exchange(aCalls) == aCalls)
  {
    return;
  }
  std::string aLine;
  char        aText[256];
  for (int i = 1; i <= 9; ++i)
  {
    const Total& t = THE_TOTALS[i];
    if (t.Calls.load() == 0)
    {
      continue;
    }
    std::snprintf(aText,
                  sizeof aText,
                  "; #%d %lld times, %lld looks %.3f s (before %lld, %.3f s), different %lld",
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
  std::fflush(f);
}
} // namespace

extern "C" void IntTools_SetReadingRules(double thePrecisionMm, int theMode)
{
  const bool wasOn = tValue.Mode != 0;
  tValue.P         = thePrecisionMm > 0 ? thePrecisionMm : 0.;
  tValue.Mode      = tValue.P > 0 && theMode >= 1 && theMode <= 3 ? theMode : 0;
  if (wasOn && tValue.Mode == 0)
  {
    sayTotals();
  }
}

IntTools_ReadingRules::Value IntTools_ReadingRules::Current()
{
  Value aValue = tValue;
  aValue.Solid = BRepClass3d_ReadingRules::Current();
  aValue.Cut   = BRepClass3d_CutRules::Current();
  return aValue;
}

IntTools_ReadingRules::Here::Here(const Value& theValue)
    : myBefore(Current())
{
  tValue = theValue;
  BRepClass3d_ReadingRules::Set(theValue.Solid);
  BRepClass3d_CutRules::Set(theValue.Cut);
}

IntTools_ReadingRules::Here::~Here()
{
  tValue = myBefore;
  BRepClass3d_ReadingRules::Set(myBefore.Solid);
  BRepClass3d_CutRules::Set(myBefore.Cut);
}

int IntTools_ReadingRules::Way(int theRule)
{
  return tValue.Mode == 0 || leftOut(theRule) ? (int)Off : tValue.Mode;
}

IntTools_ReadingRules::Path IntTools_ReadingRules::PathOf(const Adaptor3d_Curve& theCurve,
                                                          double                 theFirst,
                                                          double                 theLast,
                                                          double                 thePrecision)
{
  Path                         aPath;
  const Adaptor3d_Curve* const aCurve = &theCurve;
  aPath.D1     = [aCurve](double t, gp_Pnt& p, gp_Vec& v) { aCurve->D1(t, p, v); };
  aPath.P      = thePrecision;
  aPath.Least  = theCurve.Resolution(thePrecision);
  aPath.IsLine = theCurve.GetType() == GeomAbs_Line;
  aPath.Nodes.push_back(theFirst);
  if (theCurve.GetType() == GeomAbs_BSplineCurve)
  {
    NCollection_Array1<double> aKnots(1, theCurve.NbIntervals(GeomAbs_CN) + 1);
    theCurve.Intervals(aKnots, GeomAbs_CN);
    for (int i = aKnots.Lower(); i <= aKnots.Upper(); ++i)
    {
      if (aKnots(i) > aPath.Nodes.back() && aKnots(i) < theLast)
      {
        aPath.Nodes.push_back(aKnots(i));
      }
    }
  }
  aPath.Nodes.push_back(theLast);
  return aPath;
}

IntTools_ReadingRules::Path IntTools_ReadingRules::PathOf(const Adaptor2d_Curve2d& theCurve,
                                                          double                   theTolU,
                                                          double                   theTolV)
{
  Path                           aPath;
  const Adaptor2d_Curve2d* const aCurve = &theCurve;
  aPath.D1 = [aCurve, theTolU, theTolV](double t, gp_Pnt& p, gp_Vec& v) {
    gp_Pnt2d p2;
    gp_Vec2d v2;
    aCurve->D1(t, p2, v2);
    p.SetCoord(p2.X() / theTolU, p2.Y() / theTolV, 0.);
    v.SetCoord(v2.X() / theTolU, v2.Y() / theTolV, 0.);
  };
  aPath.P             = 1.;
  aPath.Least         = theCurve.Resolution(std::min(theTolU, theTolV));
  aPath.IsLine        = theCurve.GetType() == GeomAbs_Line;
  const double aFirst = theCurve.FirstParameter(), aLast = theCurve.LastParameter();
  aPath.Nodes.push_back(aFirst);
  if (theCurve.GetType() == GeomAbs_BSplineCurve)
  {
    NCollection_Array1<double> aKnots(1, theCurve.NbIntervals(GeomAbs_CN) + 1);
    theCurve.Intervals(aKnots, GeomAbs_CN);
    for (int i = aKnots.Lower(); i <= aKnots.Upper(); ++i)
    {
      if (aKnots(i) > aPath.Nodes.back() && aKnots(i) < aLast)
      {
        aPath.Nodes.push_back(aKnots(i));
      }
    }
  }
  aPath.Nodes.push_back(aLast);
  return aPath;
}

namespace
{
// Whether the curve stays on the piece's straight line within P: its middle lies no farther from
// it, and its directions at the two ends and the middle lead no farther away from it over half the
// piece (a wave whose middle and ends lie on the line is seen by its directions), never back.
bool straight(const IntTools_ReadingRules::Path& thePath, double theA, double theM, double theB)
{
  if (thePath.IsLine || theB - theA <= thePath.Least)
  {
    return true;
  }
  gp_Pnt pa, pm, pb;
  gp_Vec va, vm, vb;
  thePath.D1(theA, pa, va);
  thePath.D1(theM, pm, vm);
  thePath.D1(theB, pb, vb);
  const gp_Vec aChord(pa, pb);
  const double aLength = aChord.Magnitude();
  if (aLength <= gp::Resolution())
  {
    return false; // it comes back to where it began
  }
  const gp_Vec aDir = aChord / aLength;
  if (gp_Vec(pa, pm).Crossed(aDir).Magnitude() > thePath.P)
  {
    return false;
  }
  for (const gp_Vec* v : {&va, &vm, &vb})
  {
    const double aSpeed = v->Magnitude();
    if (aSpeed <= gp::Resolution())
    {
      continue; // no direction there
    }
    if (v->Dot(aDir) < 0. || v->Crossed(aDir).Magnitude() / aSpeed * (aLength / 2.) > thePath.P)
    {
      return false;
    }
  }
  return true;
}
} // namespace

bool IntTools_ReadingRules::IsStraight(const Path& thePath)
{
  const double a = thePath.Nodes.front(), b = thePath.Nodes.back();
  return b - a <= thePath.Least
         || (thePath.Nodes.size() == 2 && straight(thePath, a, (a + b) / 2., b));
}

bool IntTools_ReadingRules::Halve(const Path&                                        thePath,
                                  const std::function<bool(double)>&                 theLook,
                                  const std::function<bool(double, double, double)>& theToo,
                                  std::vector<double>*                               theCuts,
                                  int&                                               theLooks)
{
  std::deque<std::pair<double, double>> aPieces;
  for (size_t i = 0; i + 1 < thePath.Nodes.size(); ++i)
  {
    aPieces.push_back({thePath.Nodes[i], thePath.Nodes[i + 1]});
  }
  if (theCuts != nullptr)
  {
    *theCuts = thePath.Nodes;
  }
  if (theLook)
  {
    // the middle of the whole first: most curves that are not the same are told apart there
    if (aPieces.size() > 1)
    {
      ++theLooks;
      if (!theLook((thePath.Nodes.front() + thePath.Nodes.back()) / 2.))
      {
        return false;
      }
    }
    for (size_t i = 1; i + 1 < thePath.Nodes.size(); ++i)
    {
      ++theLooks;
      if (!theLook(thePath.Nodes[i]))
      {
        return false;
      }
    }
  }
  while (!aPieces.empty())
  {
    const std::pair<double, double> aPiece = aPieces.front();
    aPieces.pop_front();
    const double aMiddle = (aPiece.first + aPiece.second) / 2.;
    if (theLook)
    {
      ++theLooks;
      if (!theLook(aMiddle))
      {
        return false;
      }
    }
    if (!(aMiddle > aPiece.first && aMiddle < aPiece.second))
    {
      continue; // no number lies between: nothing left to halve
    }
    if (straight(thePath, aPiece.first, aMiddle, aPiece.second)
        && (!theToo || aPiece.second - aPiece.first <= thePath.Least
            || theToo(aPiece.first, aMiddle, aPiece.second)))
    {
      continue;
    }
    if (theCuts != nullptr)
    {
      theCuts->push_back(aMiddle);
    }
    aPieces.push_back({aPiece.first, aMiddle});
    aPieces.push_back({aMiddle, aPiece.second});
  }
  if (theCuts != nullptr)
  {
    std::sort(theCuts->begin(), theCuts->end());
  }
  return true;
}

IntTools_ReadingRules::Record::Record(int theRule)
    : NewLooks(0),
      OldLooks(0),
      myRule(theRule),
      myStart(now()),
      myNew(0.),
      myOld(0.)
{
}

void IntTools_ReadingRules::Record::NewDone()
{
  const double t = now();
  myNew += t - myStart;
  myStart = t;
}

void IntTools_ReadingRules::Record::OldDone()
{
  const double t = now();
  myOld += t - myStart;
  myStart = t;
}

bool IntTools_ReadingRules::Record::Said()
{
  return log() != nullptr;
}

void IntTools_ReadingRules::Record::Count(bool theSame)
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

void IntTools_ReadingRules::Record::Say(bool theSame, const char* theFormat, ...)
{
  Count(theSame);
  std::FILE* const f = log();
  if (f == nullptr)
  {
    return;
  }
  char    aText[512];
  va_list anArgs;
  va_start(anArgs, theFormat);
  std::vsnprintf(aText, sizeof aText, theFormat, anArgs);
  va_end(anArgs);
  const Value aValue = tValue;
  if (aValue.Mode == Condition)
  {
    std::fprintf(f,
                 "%.3f tid %d #%d %s: %s - %d look(s), %.3f ms\n",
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
      "%.3f tid %d #%d %s: %s - %s: %d look(s), %.3f ms; before %d, %.3f ms; the %s used\n",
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
      aValue.Mode == Beside ? "condition's" : "old one");
  }
  std::fflush(f);
}
