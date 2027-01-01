// EngineeringStudio 0037 (the owner's conditions, 2026-12-29): the places where a join (a boolean)
// looks at a fixed number of points - 23 pieces, 10, 11, 18 points, 15 rounds, 12 steps, 1/250 -
// look, for a drawing reading, as long as a condition asks, made only of the reading's precision P
// (what the check cannot see), the join's own tolerance T (of the edges and faces joined) and the
// sizes at hand. Off by default: OCCT's own way, line by line as before.
#ifndef _IntTools_ReadingRules_HeaderFile
#define _IntTools_ReadingRules_HeaderFile

#include <Adaptor2d_Curve2d.hxx>
#include <Adaptor3d_Curve.hxx>
#include <Standard_Macro.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include <functional>
#include <vector>
#include <BRepClass3d_ReadingRules.hxx>
#include <BRepClass3d_CutRules.hxx>

//! mode 0 off; 1 the conditions; 2 both, compared, the old result used; 3 both, compared, the
//! conditions' result used. For the calling thread.
extern "C" Standard_EXPORT void IntTools_SetReadingRules(double thePrecisionMm, int theMode);

class IntTools_ReadingRules
{
public:
  enum
  {
    Off       = 0,
    Condition = 1,
    Compare   = 2,
    Beside    = 3
  };

  struct Value
  {
    double P;
    int    Mode;
    BRepClass3d_ReadingRules::Value
      Solid; //!< 0039: the conditions of the libraries below, taken over with these
    BRepClass3d_CutRules::Value Cut; //!< 0048: the same
  };

  //! What the calling thread builds by.
  Standard_EXPORT static Value Current();

  //! What the calling thread builds by while this object lives: a join's workers take it over from
  //! the thread that asked for the join.
  class Here
  {
  public:
    Standard_EXPORT explicit Here(const Value& theValue);
    Standard_EXPORT ~Here();

  private:
    Here(const Here&);
    Here& operator=(const Here&);
    Value myBefore;
  };

  //! How place theRule (1 to 9) is decided on this thread: Off where ES_JOIN_LEAVE_OUT=<n,n,...>
  //! names it.
  Standard_EXPORT static int Way(int theRule);

  static double P() { return Current().P; }

  //! Off, or whether the old way is worked out as well.
  static bool OldToo(int theWay) { return theWay != Condition; }

  //! Whether the conditions' result is the one used.
  static bool UsesNew(int theWay) { return theWay == Condition || theWay == Beside; }

  //! A curve looked at more and more finely: a piece's middle, then the middle of each half, ...
  struct Path
  {
    std::function<void(double, gp_Pnt&, gp_Vec&)> D1; //!< point and direction at a parameter
    std::vector<double> Nodes; //!< the ends and, between them, where the curve is put together from
                               //!< pieces of its own (a B-spline's knots)
    double P;                  //!< straight: no farther than this from the piece's straight line
    double Least;  //!< a stretch of the parameter in which the curve moves no more than P
    bool   IsLine; //!< straight whatever its length
  };

  Standard_EXPORT static Path PathOf(const Adaptor3d_Curve& theCurve,
                                     double                 theFirst,
                                     double                 theLast,
                                     double                 thePrecision);

  //! A curve on a surface, in units of what is allowed in each direction: so P is 1.
  Standard_EXPORT static Path PathOf(const Adaptor2d_Curve2d& theCurve,
                                     double                   theTolU,
                                     double                   theTolV);

  //! Looks at the middle of the whole, at the nodes, then at the middle of every piece, and halves
  //! a piece as long as the curve (or theToo) is not straight there within P. False at once when
  //! theLook says no. WHY IT ENDS: a piece no longer than Least cannot leave its straight line by
  //! more than P, and every round halves the pieces. theCuts: the parameters the pieces lie
  //! between, in order.
  Standard_EXPORT static bool Halve(const Path&                                        thePath,
                                    const std::function<bool(double)>&                 theLook,
                                    const std::function<bool(double, double, double)>& theToo,
                                    std::vector<double>*                               theCuts,
                                    int&                                               theLooks);

  //! Whether the whole path is one piece, straight within P.
  Standard_EXPORT static bool IsStraight(const Path& thePath);

  //! The time and the looks one place takes, the new way and the old: said in ES_DBG_JOIN=<file>
  //! and added up.
  class Record
  {
  public:
    Standard_EXPORT explicit Record(int theRule);
    Standard_EXPORT void NewDone();
    Standard_EXPORT void OldDone();
    //! Whether anything is written: only then are the words worth making.
    Standard_EXPORT static bool Said();
    Standard_EXPORT void        Say(bool theSame, const char* theFormat, ...);
    //! Adds to the totals without a line of its own: a decision taken many times for one pair of
    //! edges, said with the pair.
    Standard_EXPORT void Count(bool theSame);
    int                  NewLooks;
    int                  OldLooks;

  private:
    int    myRule;
    double myStart, myNew, myOld;
  };
};

#endif
