#include "RotationSearch.h"
#include "alglib/src/stdafx.h"
#include "alglib/src/optimization.h"
#include "Modeling/WrapperAlglibFunction.h"
#include "Disassembly\ContactGraph.h"
#include "Disassembly\UniqueSolutionTest.h"
#include "Utility/HelpFunc.h"
#include <OpenMesh/Core/IO/MeshIO.hh>
#include <filesystem>
using std::cout;
using std::endl;
RotationSearch::RotationSearch(RotationSearchInfo* _info, bool _has_boundary)
{
	info_ = _info;
	has_boundary_ = _has_boundary;
}

RotationSearch::~RotationSearch()
{
}

double RotationSearch::Optimize()
{
    // https://www.alglib.net/derivative-free-optimization/differential-evolution.php
    // https://www.alglib.net/translator/man/manual.cpp.html#example_mindf_gdemo_auto

    // initial setting
    Eigen::VectorXd x;
    info_->GetInitialX(x);
    info_->SetAssemblyModelToInitial();

    //x_Optimize_ = x; // debug

    double initial_f = ObjectiveFunction();
    cout << "Compute initial rotation violation measure: " << initial_f << endl;

    cout << endl << "Check Initial constraint violations:" << endl;
    CheckConstraintsViolation(info_);

    int num_variable = info_->GetParameterNum();
    alglib::real_1d_array x_initial;
    x_initial.setlength(num_variable);
    for (int i = 0; i < num_variable; ++i)
    {
        x_initial[i] = x[i];
    }

    // tuning parameters
    alglib::ae_int_t maxits =500;//1;// 
    alglib::ae_int_t population_size =10 * num_variable; // 4;// //   // default is 10*N
    double stoping_eps_f = 0.00001; //1;
    double rho1 = 100000;// coefficient for L1 penalty
    double rho2 = 0;// coefficient for L2 penalty

    alglib::real_1d_array scale;// all variables have unit scale
    scale.setlength(num_variable);
    for (int i = 0; i < num_variable; ++i)
    {
        scale[i] = 1;
    }


    alglib::mindfstate state;

    //
    // Create optimizer object
    //
    alglib::mindfcreate(x_initial, state);
    alglib::mindfsetscale(state, scale);

    //
    // Choose  one of the nonlinear  programming  solvers  supported  by  MINDF
    // optimizer.
    //
    // This example shows how to use GDEMO (Generalized Differential Evolution,
    // MultiObjective) solver working in a single-objective mode. This solver
    // uses an adaptive choice of DE parameters (crossover, weight and strategy),
    // automatically choosing the most appropriate settings during the optimization.
    //
    // Thus, the only tunable parameters are:
    // * iterations count
    // * population size
    // * algorithm profile (ROBUST or QUICK)
    //
    // The latter two parameters can be omitted, the solver will use a default
    // population size (10*N in the current version) and a default profile (ROBUST
    // one).
    //
    // Metaheuristics typically need hundreds or thousands of iterations to converge,
    // in this example we set 200 iterations. Good values for population size
    // are between 5*N and 20*N, with 5*N being recommended for easy problems
    // and 20*N (or more) being recommended for difficult problems with multiple
    // extrema, many cross-interacting variables and/or noise.
    // 
    // In addition to these parameters it is also possible to specify a so-called
    // 'profile' - a set of recommendations regarding decisions algorithm is allowed
    // to make during parameters autotuning:
    // * the ROBUST profile is a default option. The solver tries only conservative
    //   strategies that have low probability of a failure (stagnation far away
    //   from the solution)
    // * the QUICK profile is intended  to  facilitate accelerated  convergence on
    //   medium-complexity problems at the cost of (sometimes) having premature
    //   convergence on difficult multi-extremal problems. It most often results
    //   in a 2x-3x higher convergence speed than the ROBUST profile.
    //
    // In this simple example we do not provide variable bounds and scales; however,
    // on real life problems it is very important to box as many variables as possible
    // (it helps to generate initial population and to avoid bad parameter values)
    // and to provide variable scales. Differential Evolution itself is scale-invariant;
    // however, penalties for constraint violation are scale-dependent.
    //
    //alglib::ae_int_t maxits = 10000;
    alglib::mindfsetalgogdemo(state, maxits, population_size);// TODO tuning population size, default is 10*N
    alglib::mindfsetgdemoprofilerobust(state);

    //
    // Unlike smooth solvers, metaheuristics do not have well-defined stopping criteria.
    // It is recommended to run the solver until iterations budget is exhausted.
    //
    // However, it is possible to let the solver stop early, when either:
    // * subpopulation target values (2N+1 best individuals) are within
    //   EPS from the best one so far (function values seem to converge)
    // * or 2N+1-subpopulation target values AND variable values are within EPS from
    //   the best solution so far
    //
    // Both conditions are heuristics that may fail. The fact that many candidate
    // objective values have clustered within EPS of the best objective value so far
    // usually means that we are somewhere within [0.1EPS,10EPS] away from the true
    // solution; however, on difficult problems this condition may fire too early.
    //
    // Imposing an additional requirement that variable values have clustered  too
    // may prevent us from premature  stopping. However, on multi-extremal and/or
    // noisy problems too many individuals may be trapped away from the  optimum,
    // preventing this condition from activation.
    //
    // The summary is that stopping criteria are heavily problem-dependent.
    //
    // this condition is on function value only
    // can use mindfsetcondfx to check both function and variable values
    alglib::mindfsetcondf(state, stoping_eps_f);

    alglib::real_1d_array box_constraint_lower;
    alglib::real_1d_array box_constraint_upper;
    box_constraint_lower.setlength(num_variable);
    box_constraint_upper.setlength(num_variable);
    for (int i = 0; i < num_variable; ++i)
    {
        // vertex position variables
        box_constraint_lower[i] = 0.0;
        box_constraint_upper[i] = 2.0 * M_PI;
    }
    alglib::mindfsetbc(state, box_constraint_lower, box_constraint_upper);

    //
    // Set nonlinear constraints.
    //
    // ALGLIB  supports  any  combination  of  box,  linear  and  nonlinear
    // constraints. This specific example uses only nonlinear ones.
    //
    // Since  version  4.01,  ALGLIB  supports  the  most  general  form of
    // nonlinear constraints: two-sided   constraints  NL<=C(x)<=NU,   with
    // elements being possibly infinite (means that this specific bound  is
    // ignored). It includes equality constraints,  upper/lower  inequality
    // constraints, range constraints. In particular, a pair of constraints
    //
    //        x2-exp(x0)       = 0
    //        x0^2 + x1^2 - 1 <= 0
    //
    // can be specified by passing NL=[0,-INF], NU=[0,0] to mindfsetnlc2().
    // Constraining functions themselves are passed as a part  of a problem
    // target vector (see below).
    //
    //
    // Unlike smooth optimizers like SQP which naturally include linear and
    // nonlinear constraints into the  algorithm,  derivative-free  methods
    // often need special strategies to deal with them, with each  strategy
    // having its own limitations:
    //
    // * an L2 penalty,  which  has  good  global  constraint   enforcement
    //   properties, but usually allows some moderate constraint violation
    //
    // * an L1 penalty, which has potential to enforce constraints exactly,
    //   but has somewhat weaker ability to move iterations from  far  away
    //   points closer to the feasible area. It also  has  somewhat  harder
    //   numerical properties, needing more iterations to converge.
    //
    // * a combined L1/L2 penalty, which is a good compromise
    //
    // The code below sets constraints bounds and tells the solver  to  use
    // a mixed L1/L2 penalized strategy.
    //
    // NOTE: box constraints require no special handling.
    //
    alglib::real_1d_array nl;
    nl.setlength(GetNumEqualityConstraints() + GetNumInequalityConstraints());
    for (int iEq = 1; iEq < GetNumEqualityConstraints(); ++iEq)
    {
        nl[iEq] = 0.0;
    }
    for (int iIneq = 0; iIneq < GetNumInequalityConstraints(); ++iIneq)
    {
        nl[iIneq + GetNumEqualityConstraints()] = -std::numeric_limits<double>::infinity();
    }
    alglib::real_1d_array nu;
    nu.setlength(GetNumEqualityConstraints() + GetNumInequalityConstraints());
    for (int iConstraint = 0; iConstraint < GetNumEqualityConstraints() + GetNumInequalityConstraints(); ++iConstraint)
    {
        nu[iConstraint] = 0.0;
    }

    alglib::mindfsetnlc2(state, nl, nu);
    alglib::mindfsetgdemopenalty(state, rho1, rho2);

	// alglib::mindfusetimers(state, use_timers); somehow does not work, use c++ 11 chrono to do timing
	auto t_start = std::chrono::high_resolution_clock::now();


    //
    // Optimize and test results.
    //
    // The optimizer object accepts vector function  with  its  first  component
    // being a target and subsequent components being nonlinear constraints.
    //
    // So, our vector function has the following form
    //
    //     {f0,f1,f2} = { x0+x1 , x2-exp(x0) , x0^2+x1^2-1 }
    //
    // with f0 being target function, f1 being equality constraint "f1=0",
    // f2 being inequality constraint "f2<=0".
    //
    //
    //
    // The commercial ALGLIB has two important improvements over the free edition:
    // * callback parallelism
    // * SIMD kernels for candidate points generation
    //
    // Differential evolution evaluates objectives/constraints in large batches.
    // When the batch takes more than several milliseconds to process, it makes
    // sense to compute function values at different points in parallel. It is
    // called 'callback parallelism'.
    //
    // Another useful performance improvement is an ability to utilize SIMD for
    // massive random numbers generation and mutation/crossover. The performance
    // impact of these operations can be noticeable when solving problems with
    // cheap objectives.
    //
    // Optimize and evaluate results
    // we have to change our class member function to a normal function
    // check https://www.zhihu.com/question/411373289
    WrapperAlglibFunction::broker_RotationSearchFunction =
        std::bind(&RotationSearch::ObjectiveNConstraintFunction, this,
            std::placeholders::_1, std::placeholders::_2, std::placeholders::_3);
    alglib::mindfoptimize(state, WrapperAlglibFunction::wrapper_RotationSearchFunction);
    alglib::mindfreport rep;
    alglib::real_1d_array x_optimal;

    /*************************************************************************
        This structure stores optimization report:
        * f                         objective value at the solution
        * iterationscount           total number of inner iterations
        * nfev                      number of gradient evaluations
        * terminationtype           termination type (see below)
        * bcerr                     maximum violation of box constraints
        * lcerr                     maximum violation of linear constraints
        * nlcerr                    maximum violation of nonlinear constraints

        If timers were activated, the structure also stores running times:
        * timesolver                time (in seconds, stored as a floating-point
                                    value) spent in the solver itself. Time spent
                                    in the user callback is not included.
                                    See 'TIMERS' below for more information.
        * timecallback              time (in seconds, stored as a floating-point
                                    value) spent in the user callback.
                                    See 'TIMERS' below for more information.
        * timetotal                 total time spent during the optimization,
                                    including both the solver and callbacks.
                                    See 'TIMERS' below for more information.
        In  order  to  activate timers, the caller has to  call  mindfusetimers()
        function.

        Other fields of this structure are not documented and should not be used!

        TERMINATION CODES

        TerminationType field contains completion code, which can be:
          -8    internal integrity control detected  infinite  or  NAN  values  in
                function/gradient. Abnormal termination signalled.
          -3    box constraints are inconsistent
          -1    inconsistent parameters were passed:
                * penalty parameter is zero, but we have nonlinear constraints
                  set by mindfsetnlc2()
           1    function value has converged within epsf
           2    sampling radius decreased below epsx
           5    MaxIts steps was taken
           7    stopping conditions are too stringent,
                further improvement is impossible,
                X contains best point found so far.
           8    User requested termination via mindfrequesttermination()
    ***************************************************************************************/
    alglib::mindfresults(state, x_optimal, rep);

    // report the optimization result
    cout << "Scaled constraint violations:" << endl;
    cout << "box constraints maximum violation = " << rep.bcerr << endl;
    cout << "linear constraints maximum violation = " << rep.lcerr << endl;
    cout << "nonlinear constraints maximum violation = " << rep.nlcerr << endl;

    if (rep.terminationtype < 0)
    {
        printf("!!!!!!!WARNINGINGINGING!!!!!!!!!! Optimization failed with code %d\n", rep.terminationtype);
    }
    else
    {
        printf("Optimization completed successfully with code %d\n", rep.terminationtype);
    }


    auto t_end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> duration = t_end - t_start;
    cout << "TIMERS: " << endl;
    cout << "   Total time: " << duration.count() << " seconds" << endl;
    

    cout << "initial objective f = " << initial_f << endl;
    cout << "optimal objective f = " << rep.f << endl;

    if (x_optimal.length() != num_variable)
    {
        cout << "ERROR: x_optimal.length() != num_variable" << endl;
        return -1;
	}
    Eigen::VectorXd x_optimal_eigen(num_variable);
    for (int i = 0; i < num_variable; ++i)
    {
        x_optimal_eigen[i] = x_optimal[i];
    }

    // check if x_optimal has nan or inf values
    for (int iX = 0; iX < num_variable; ++iX)
    {
        if (std::isinf(x_optimal_eigen[iX]))
        {
            cout << "ERROR: x_optimal[" << iX << "] is Inf" << endl;
        }
        if (std::isnan(x_optimal_eigen[iX]))
        {
            cout << "ERROR: x_optimal[" << iX << "] is NaN" << endl;
        }
        //if (abs(x_optimal_eigen[iX]) > 1.0)
        //{
        //    cout << "WARNING: x_optimal[" << iX << "] is too large: " << x_optimal_eigen[iX] << endl;
        //}
    }

    cout << "Compute optimal objective function value: " << endl;

    info_->UpdateAssemblyModel(x_optimal_eigen);
    double optimal_f = ObjectiveFunction(1);

    if (optimal_f != rep.f)
    {
        cout << "ERROR Optimal objective function value is not consistent with the value computed by the function, error = " << abs(optimal_f - rep.f) << endl;
		cout << "rep.f = " << rep.f << ", optimal_f = " << optimal_f << endl;
    }


    // debug
    cout << "num equality constraint = " << GetNumEqualityConstraints() << endl;
    cout << "num inequality constraint = " << GetNumInequalityConstraints() << endl;


    cout << endl << "Check Optimal constraint violations:" << endl;
    bool debug_check_constraints = true;
    CheckConstraintsViolation(info_, debug_check_constraints);

    return rep.f;

//return 0.0;
}

void RotationSearch::ObjectiveNConstraintFunction(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr)
{
    Eigen::VectorXd x(_x.length());
    for (int iDof = 0; iDof < _x.length(); ++iDof)
    {
        x[iDof] = _x[iDof];
        if (std::isnan(x[iDof])) {
            cout << "x[" << iDof << "] is NaN" << endl;
        }
    }
    info_->UpdateAssemblyModel(x);

    // ------------------ Objective function -----------------------------------

    double f_objective = ObjectiveFunction();
    cout << "f_objective = " << f_objective << " ";
    if (std::isnan(f_objective)) {
        cout << "f_objective returned NaN" << endl;
    }
    if (std::isinf(f_objective)) {
        cout << "f_objective returned Inf" << endl;
    }

    // ------------------ Equality constraint -----------------------------------

    Eigen::VectorXd f_OffsetDirectionNorm;
    Eigen::MatrixXd jacobian_OffsetDirectionNorm;// not used
    info_->OffsetDirectionNorm(f_OffsetDirectionNorm, jacobian_OffsetDirectionNorm);
    for (int i = 0; i < f_OffsetDirectionNorm.size(); ++i) {
        if (std::isnan(f_OffsetDirectionNorm[i])) {
            cout << "OffsetDirectionNorm constraint " << i << " returned NaN" << endl;
        }
    }
    for (int i = 0; i < f_OffsetDirectionNorm.size(); ++i) {
        if (std::isinf(f_OffsetDirectionNorm[i])) {
            cout << "OffsetDirectionNorm constraint " << i << " returned Inf" << endl;
        }
    }

    Eigen::VectorXd f_EdgePerpendicularToOffsetDirection;
    Eigen::MatrixXd jacobian_EdgePerpendicularToOffsetDirection;// not used
    info_->EdgePerpendicularToOffsetDirection(f_EdgePerpendicularToOffsetDirection, jacobian_EdgePerpendicularToOffsetDirection);
    for (int i = 0; i < f_EdgePerpendicularToOffsetDirection.size(); ++i) {
        if (std::isnan(f_EdgePerpendicularToOffsetDirection[i])) {
            cout << "EdgePerpendicularToOffsetDirection constraint " << i << " returned NaN" << endl;
        }
    }
    for (int i = 0; i < f_EdgePerpendicularToOffsetDirection.size(); ++i) {
        if (std::isinf(f_EdgePerpendicularToOffsetDirection[i])) {
            cout << "EdgePerpendicularToOffsetDirection constraint " << i << " returned Inf" << endl;
        }
    }

    Eigen::VectorXd f_KeyContactNormalPerpendicularToRelativeVelocity;
    Eigen::MatrixXd jacobian_KeyContactNormalPerpendicularToRelativeVelocity;// not used
    info_->KeyContactNormalPerpendicularToRelativeVelocity(f_KeyContactNormalPerpendicularToRelativeVelocity, jacobian_KeyContactNormalPerpendicularToRelativeVelocity);
    for (int i = 0; i < f_KeyContactNormalPerpendicularToRelativeVelocity.size(); ++i) {
        if (std::isnan(f_KeyContactNormalPerpendicularToRelativeVelocity[i])) {
            cout << "KeyContactNormalPerpendicularToRelativeVelocity constraint " << i << " returned NaN" << endl;
        }
    }
    for (int i = 0; i < f_KeyContactNormalPerpendicularToRelativeVelocity.size(); ++i) {
        if (std::isinf(f_KeyContactNormalPerpendicularToRelativeVelocity[i])) {
            cout << "KeyContactNormalPerpendicularToRelativeVelocity constraint " << i << " returned Inf" << endl;
        }
    }

    // ------------------ Inequality constraint -----------------------------------

    Eigen::VectorXd f_KeyContactSide;
    Eigen::MatrixXd jacobian_KeyContactSide;// not used
    info_->KeyContactSide(f_KeyContactSide, jacobian_KeyContactSide);
    for (int i = 0; i < f_KeyContactSide.size(); ++i) {
        if (std::isnan(f_KeyContactSide[i])) {
            cout << "KeyContactSide constraint " << i << " returned NaN" << endl;
        }
    }
    for (int i = 0; i < f_KeyContactSide.size(); ++i) {
        if (std::isinf(f_KeyContactSide[i])) {
            cout << "KeyContactSide constraint " << i << " returned Inf" << endl;
        }
    }

    Eigen::VectorXd f_KeyContactRelation;
    Eigen::MatrixXd jacobian_KeyContactRelation;// not used
    info_->KeyContactRelation(f_KeyContactRelation, jacobian_KeyContactRelation);
    for (int i = 0; i < f_KeyContactRelation.size(); ++i) {
        if (std::isnan(f_KeyContactRelation[i])) {
            cout << "KeyContactRelation constraint " << i << " returned NaN" << endl;
        }
    }
    for (int i = 0; i < f_KeyContactRelation.size(); ++i) {
        if (std::isinf(f_KeyContactRelation[i])) {
            cout << "KeyContactRelation constraint " << i << " returned Inf" << endl;
        }
    }

    Eigen::VectorXd f_NoBlocking;
    Eigen::MatrixXd jacobian_NoBlocking;// not used
    info_->NoBlocking(f_NoBlocking, jacobian_NoBlocking);
    for (int i = 0; i < f_NoBlocking.size(); ++i) {
        if (std::isnan(f_NoBlocking[i])) {
            cout << "NoBlocking constraint " << i << " returned NaN" << endl;
        }
    }


    Eigen::VectorXd f_AllTetrahedronVolume;
    Eigen::MatrixXd jacobian_AllTetrahedronVolume;// not used
    info_->AllTetrahedronVolume(f_AllTetrahedronVolume, jacobian_AllTetrahedronVolume);
    for (int i = 0; i < f_AllTetrahedronVolume.size(); ++i) {
        if (std::isnan(f_AllTetrahedronVolume[i])) {
            cout << "AllTetrahedronVolume constraint " << i << " returned NaN" << endl;
        }
    }
    for (int i = 0; i < f_AllTetrahedronVolume.size(); ++i) {
        if (std::isinf(f_AllTetrahedronVolume[i])) {
            cout << "AllTetrahedronVolume constraint " << i << " returned Inf" << endl;
        }
    }

    //   Eigen::VectorXd f_KeyContactNormalAngle;
       //Eigen::MatrixXd jacobian_KeyContactNormalAngle;
       //info_->KeyContactNormalAngle(f_KeyContactNormalAngle, jacobian_KeyContactNormalAngle);
    //   for (int i = 0; i < f_KeyContactNormalAngle.size(); ++i) {
    //       if (std::isnan(f_KeyContactNormalAngle[i])) {
    //           cout << "KeyContactNormalAngle constraint " << i << " returned NaN" << endl;
    //       }
       //}
    //   for (int i = 0; i < jacobian_KeyContactNormalAngle.rows(); ++i) {
    //       for (int j = 0; j < jacobian_KeyContactNormalAngle.cols(); ++j) {
    //           if (std::isnan(jacobian_KeyContactNormalAngle(i, j))) {
    //               cout << "KeyContactNormalAngle constraint " << i << " gradient " << j << " returned NaN" << endl;
    //           }
    //       }
    //   }

    Eigen::VectorXd f_OffsetVertexInsideGlobalShape;
    Eigen::MatrixXd jacobian_OffsetVertexInsideGlobalShape;// not used
    Eigen::VectorXd f_TopVertexOutsideGlobalShape;
    Eigen::MatrixXd jacobian_TopVertexOutsideGlobalShape;// not used
    if (!has_boundary_)
    {

        info_->OffsetVertexInsideGlobalShape(f_OffsetVertexInsideGlobalShape, jacobian_OffsetVertexInsideGlobalShape);
        for (int i = 0; i < f_OffsetVertexInsideGlobalShape.size(); ++i) {
            if (std::isnan(f_OffsetVertexInsideGlobalShape[i])) {
                cout << "OffsetVertexInsideGlobalShape constraint " << i << " returned NaN" << endl;
            }
        }
        for (int i = 0; i < f_OffsetVertexInsideGlobalShape.size(); ++i) {
            if (std::isinf(f_OffsetVertexInsideGlobalShape[i])) {
                cout << "OffsetVertexInsideGlobalShape constraint " << i << " returned Inf" << endl;
            }
        }

        info_->TopVertexOutsideGlobalShape(f_TopVertexOutsideGlobalShape, jacobian_TopVertexOutsideGlobalShape);
        for (int i = 0; i < f_TopVertexOutsideGlobalShape.size(); ++i) {
            if (std::isnan(f_TopVertexOutsideGlobalShape[i])) {
                cout << "TopVertexOutsideGlobalShape constraint " << i << " returned NaN" << endl;
            }
        }
        for (int i = 0; i < f_TopVertexOutsideGlobalShape.size(); ++i) {
            if (std::isinf(f_TopVertexOutsideGlobalShape[i])) {
                cout << "TopVertexOutsideGlobalShape constraint " << i << " returned Inf" << endl;
            }
        }
    }


    // ------------------ Combine objective function and constraints -----------------------------------

    int num_equality = GetNumEqualityConstraints();
    int num_inequality = GetNumInequalityConstraints();

    _f[0] = f_objective;
    for (int i = 0; i < f_OffsetDirectionNorm.size(); ++i)
    {
        _f[i + 1] = f_OffsetDirectionNorm[i];
    }
    for (int i = 0; i < f_EdgePerpendicularToOffsetDirection.size(); ++i)
    {
        _f[i + 1 + f_OffsetDirectionNorm.size()] = f_EdgePerpendicularToOffsetDirection[i];
    }
    for (int i = 0; i < f_KeyContactNormalPerpendicularToRelativeVelocity.size(); ++i)
    {
        _f[i + 1 + f_OffsetDirectionNorm.size() + f_EdgePerpendicularToOffsetDirection.size()] = f_KeyContactNormalPerpendicularToRelativeVelocity[i];
    }
    //   for (int i = 0; i < f_AllTetrahedronVolume.size(); ++i)
    //   {
    //       _f[i + 1 + num_equality + f_KeyContactDirection.size()] = f_AllTetrahedronVolume[i];
       //}
    for (int i = 0; i < f_KeyContactSide.size(); ++i)
    {
        _f[i + 1 + num_equality] = f_KeyContactSide[i];
    }
    for (int i = 0; i < f_KeyContactRelation.size(); ++i)
    {
        _f[i + 1 + num_equality + f_KeyContactSide.size()] = f_KeyContactRelation[i];
    }
    for (int i = 0; i < f_OffsetVertexInsideGlobalShape.size(); ++i)
    {
        _f[i + 1 + num_equality + /* f_AllTetrahedronVolume.size()*/ +f_KeyContactSide.size() + f_KeyContactRelation.size()] = f_OffsetVertexInsideGlobalShape[i];
    }
    for (int i = 0; i < f_TopVertexOutsideGlobalShape.size(); ++i)
    {
        _f[i + 1 + num_equality + /*f_AllTetrahedronVolume.size()*/ +f_KeyContactSide.size() + f_KeyContactRelation.size() + f_OffsetVertexInsideGlobalShape.size()] = f_TopVertexOutsideGlobalShape[i];
    }
    for (int i = 0; i < f_NoBlocking.size(); ++i)
    {
        _f[i + 1 + num_equality + /*f_AllTetrahedronVolume.size()*/ +f_KeyContactSide.size() + f_KeyContactRelation.size() + f_OffsetVertexInsideGlobalShape.size() + f_TopVertexOutsideGlobalShape.size()] = f_NoBlocking[i];
    }
    //   for (int i = 0; i < f_KeyContactNormalAngle.size(); ++i)
    //   {
    //       _f[i + 1 + num_equality + /*f_KeyContactDirection.size() + f_AllTetrahedronVolume.size()*/ + f_KeyContactSide.size() + f_KeyContactRelation.size() + f_OffsetVertexInsideGlobalShape.size() + f_TopVertexOutsideGlobalShape.size() + f_NoBlocking.size()] = f_KeyContactNormalAngle[i];
       //}

    //cout << "CHECK CONSTRAINT VIOLATIONS at function evaluation: ";
    //CheckConstraintsViolation(info_, false);

}

double RotationSearch::ObjectiveFunction(int _debug) const
{
    double offset_distance = 0.1;

    bool crop_collision = false;
    RenderElements temp_render_elements;// not used
    ShellAssembly* shell_assembly = info_->GetAssemblyModel_ToModify();

    //// save  base surface mesh
    //if (_debug != 0)
    //{
    //    const OpenPolyMesh& base_surface = *(shell_assembly->GetBaseSurface()->GetBaseSurface());
    //    string filename = "C:\\Users\\15539\\Desktop\\test\\realrotationsearch\\surface.obj";
    //
    //    if (_debug == 2)
    //    {
    //        filename = "C:\\Users\\15539\\Desktop\\test\\realrotationsearchtest\\surface.obj";
    //    }
    //
    //    // write parts_geometry[iPart] to obj file
    //    OpenMesh::IO::write_mesh(base_surface, filename);
    //    
    //}

    bool log_info = false;
    shell_assembly->ComputePartGeometry(offset_distance, crop_collision, temp_render_elements, log_info);
    vector<OpenPolyMesh> parts_geometry;
    shell_assembly->GetPartGeometry(parts_geometry);
    // use ConvertOpenMeshToPolyMesh for testing
    vector<shared_ptr<PolyMesh<double>>> parts_geometry_PolyMeshtype;
    for (int iPart = 0; iPart < parts_geometry.size(); ++iPart)
    {
        shared_ptr<PolyMesh<double>> polyMesh = make_shared<PolyMesh<double>>();
        ConvertOpenMeshToPolyMesh(parts_geometry[iPart], *polyMesh);
        parts_geometry_PolyMeshtype.push_back(polyMesh);
    }

    // construct the contact graph
    shared_ptr<ContactGraph<double>> contact_graph;
    contact_graph = make_shared<ContactGraph<double>>();
    vector<bool> atboundary;
    atboundary.assign(parts_geometry_PolyMeshtype.size(), false);
    atboundary[0] = true;
    contact_graph->buildFromMeshes(parts_geometry_PolyMeshtype, atboundary, 1e-3);

    if (_debug != 0 )
    {
        // save parts_geometry to obj files
        for (int iPart = 0; iPart < parts_geometry.size(); ++iPart)
        {
            string filename = "C:/project/CoMotionPuzzle/NonSequentialAssembly/Data/Result/general_save/part_" + std::to_string(iPart) + ".obj";
    
            // write parts_geometry[iPart] to obj file
            OpenMesh::IO::write_mesh(parts_geometry[iPart], filename);
        }
    }

    bool is_2D = false;
    bool is_translation_only = false;
    UniqueSolutionTest unique_solution_test(*info_->GetTargetPackedVelocity(), contact_graph, is_2D, info_->GetToleranceEqual(), is_translation_only);

    double linear_program_value = 0.0;
    int unique_id = unique_solution_test.LinearProgramValue(info_->GetLpTolerance(),info_->GetToleranceT(),  info_->GetRankTolerance(), linear_program_value);

    //cout << "RotationViolationMeasure: linear_program_value = " << linear_program_value << ", is_solution_unique = " << is_solution_unique << endl;

	// for debug, save the part geometry if the linear_program_value is close to zero
    if (0)
    {
        static int count_save = 0;
        if (linear_program_value < 1e-6)
        {
            std::string folderPath = "C:/project/CoMotionPuzzle/NonSequentialAssembly/Data/Result/general_save/" + std::to_string(count_save);

            // Check and create directory if it doesn't exist
            if (!std::filesystem::exists(folderPath)) {
                if (!std::filesystem::create_directories(folderPath)) {
                    std::cerr << "Failed to create directory: " << folderPath << std::endl;
                }
            }

            // save parts_geometry to obj files
            for (int iPart = 0; iPart < parts_geometry.size(); ++iPart)
            {
                string filename = folderPath + "/part_" + std::to_string(iPart) + ".obj";


                // write parts_geometry[iPart] to obj file
                OpenMesh::IO::write_mesh(parts_geometry[iPart], filename);
            }

            count_save++;
        }
    }

    return linear_program_value;
}


void RotationSearch::CheckConstraintsViolation(const RotationSearchInfo* _info, bool _debug)
{
    //cout << endl << "Check Optimal constraint violations:" << endl;
    Eigen::VectorXd f_offset_direction_norm;
    Eigen::MatrixXd jacobian_offset_direction_norm;
    info_->OffsetDirectionNorm(f_offset_direction_norm, jacobian_offset_direction_norm);
    int num_offset_direction_norm = f_offset_direction_norm.size();
    for (int i = 0; i < num_offset_direction_norm; ++i)
    {
        //cout << "optimal offset direction norm constraint " << i << " = " << f_offset_direction_norm[i] << endl;
        if (std::abs(f_offset_direction_norm[i]) > 1e-6)
        {
            cout << "offset direction norm constraint " << i << " is not satisfied: " << f_offset_direction_norm[i] << endl;
        }
    }
    Eigen::VectorXd f_edge_perpendicular_to_offset_direction;
    Eigen::MatrixXd jacobian_edge_perpendicular_to_offset_direction;
    info_->EdgePerpendicularToOffsetDirection(f_edge_perpendicular_to_offset_direction, jacobian_edge_perpendicular_to_offset_direction);
    int num_edge_perpendicular_to_offset_direction = f_edge_perpendicular_to_offset_direction.size();
    for (int i = 0; i < num_edge_perpendicular_to_offset_direction; ++i)
    {
        //cout << "optimal edge perpendicular to offset direction constraint " << i << " = " << f_edge_perpendicular_to_offset_direction[i] << endl;
        if (std::abs(f_edge_perpendicular_to_offset_direction[i]) > 1e-6)
        {
            cout << "edge perpendicular to offset direction constraint " << i << " is not satisfied: " << f_edge_perpendicular_to_offset_direction[i] << endl;
        }
    }
    Eigen::VectorXd f_key_contact_normal_perpendicular_to_relative_velocity;
    Eigen::MatrixXd jacobian_key_contact_normal_perpendicular_to_relative_velocity;
    info_->KeyContactNormalPerpendicularToRelativeVelocity(f_key_contact_normal_perpendicular_to_relative_velocity, jacobian_key_contact_normal_perpendicular_to_relative_velocity);
    int num_key_contact_normal_perpendicular_to_relative_velocity = f_key_contact_normal_perpendicular_to_relative_velocity.size();
    for (int i = 0; i < num_key_contact_normal_perpendicular_to_relative_velocity; ++i)
    {
        //cout << "optimal key contact normal perpendicular to relative velocity constraint " << i << " = " << f_key_contact_normal_perpendicular_to_relative_velocity[i] << endl;
        if (std::abs(f_key_contact_normal_perpendicular_to_relative_velocity[i]) > 1e-6)
        {
            cout << "key contact normal perpendicular to relative velocity constraint " << i << " is not satisfied: " << f_key_contact_normal_perpendicular_to_relative_velocity[i] << endl;
        }
    }

       // check key contact side
    Eigen::VectorXd f_key_contact_side;
    Eigen::MatrixXd jacobian_key_contact_side;
    info_->KeyContactSide(f_key_contact_side, jacobian_key_contact_side);
    int num_key_contact_side = f_key_contact_side.size();
    for (int i = 0; i < num_key_contact_side; ++i)
    {
        //cout << "optimal key contact side constraint " << i << " = " << f_key_contact_side[i] << endl;
        if (f_key_contact_side[i] > 1e-6)
        {
            cout << "key contact side constraint " << i << " is not satisfied: " << f_key_contact_side[i] << endl;
        }
    }

    // check key contact relation
    Eigen::VectorXd f_key_contact_relation;
    Eigen::MatrixXd jacobian_key_contact_relation;
    info_->KeyContactRelation(f_key_contact_relation, jacobian_key_contact_relation);
    int num_key_contact_relation = f_key_contact_relation.size();
    for (int i = 0; i < num_key_contact_relation; ++i)
    {
        //cout << "optimal key contact relation constraint " << i << " = " << f_key_contact_relation[i] << endl;
        if (f_key_contact_relation[i] > 1e-6)
        {
            cout << "key contact relation constraint " << i << " is not satisfied: " << f_key_contact_relation[i] << endl;
        }
    }


    // check all tetrahedron volume
    Eigen::VectorXd f_all_tetrahedron_volume;
    Eigen::MatrixXd jacobian_all_tetrahedron_volume;
    info_->AllTetrahedronVolume(f_all_tetrahedron_volume, jacobian_all_tetrahedron_volume);
    int num_all_tetrahedron_volume = f_all_tetrahedron_volume.size();
    for (int i = 0; i < num_all_tetrahedron_volume; ++i)
    {
        //cout << "optimal all tetrahedron volume constraint " << i << " = " << f_all_tetrahedron_volume[i] << endl;
        if (f_all_tetrahedron_volume[i] > 1e-6)
        {
            cout << "all tetrahedron volume constraint " << i << " is not satisfied: " << f_all_tetrahedron_volume[i] << endl;
        }
    }

    if (!has_boundary_)
    {
        // check offset vertex inside global shape
        Eigen::VectorXd f_offset_vertex_inside_global_shape;
        Eigen::MatrixXd jacobian_offset_vertex_inside_global_shape;
        info_->OffsetVertexInsideGlobalShape(f_offset_vertex_inside_global_shape, jacobian_offset_vertex_inside_global_shape);
        int num_offset_vertex_inside_global_shape = f_offset_vertex_inside_global_shape.size();
        for (int i = 0; i < num_offset_vertex_inside_global_shape; ++i)
        {
            //cout << "optimal offset vertex inside global shape constraint " << i << " = " << f_offset_vertex_inside_global_shape[i] << endl;
            if (f_offset_vertex_inside_global_shape[i] > 1e-6)
            {
                cout << "offset vertex inside global shape constraint " << i << " is not satisfied: " << f_offset_vertex_inside_global_shape[i] << endl;
            }
        }

        // check vertex outside global shape
        Eigen::VectorXd f_vertex_outside_global_shape;
        Eigen::MatrixXd jacobian_vertex_outside_global_shape;
        info_->TopVertexOutsideGlobalShape(f_vertex_outside_global_shape, jacobian_vertex_outside_global_shape);
        int num_vertex_outside_global_shape = f_vertex_outside_global_shape.size();
        for (int i = 0; i < num_vertex_outside_global_shape; ++i)
        {
            //cout << "optimal vertex outside global shape constraint " << i << " = " << f_vertex_outside_global_shape[i] << endl;
            if (f_vertex_outside_global_shape[i] > 1e-6)
            {
                cout << "top vertex outside global shape constraint " << i << " is not satisfied: " << f_vertex_outside_global_shape[i] << endl;
            }
        }
    }

    // check no blocking 
    Eigen::VectorXd f_no_blocking;
    Eigen::MatrixXd jacobian_no_blocking;
    info_->NoBlocking(f_no_blocking, jacobian_no_blocking);
    int num_no_blocking = f_no_blocking.size();
    for (int i = 0; i < num_no_blocking; ++i)
    {
        //cout << "optimal no blocking constraint " << i << " = " << f_no_blocking[i] << endl;
        if (f_no_blocking[i] > 1e-6)
        {
            cout << "no blocking constraint " << i << " is not satisfied: " << f_no_blocking[i] << endl;
        }
    }

    //   Eigen::VectorXd f_key_contact_normal_angle;
       //Eigen::MatrixXd jacobian_key_contact_normal_angle;
    //   info_->KeyContactNormalAngle(f_key_contact_normal_angle, jacobian_key_contact_normal_angle);
    //   int num_key_contact_normal_angle = f_key_contact_normal_angle.size();
    //   for (int i = 0; i < num_key_contact_normal_angle; ++i)
    //   {
    //       //cout << "optimal key contact normal angle constraint " << i << " = " << f_key_contact_normal_angle[i] << endl;
    //       if (f_key_contact_normal_angle[i] > 1e-6)
    //       {
    //           cout << "key contact normal angle constraint " << i << " is not satisfied: " << f_key_contact_normal_angle[i] << endl;
    //       }
       //}

}