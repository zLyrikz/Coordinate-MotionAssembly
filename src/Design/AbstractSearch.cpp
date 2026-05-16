#include "AbstractSearch.h"
#include "alglib/src/stdafx.h"
#include "alglib/src/optimization.h"
#include "Modeling/WrapperAlglibFunction.h"
#include "Disassembly/ContactGraph.h"
#include "Disassembly/UniqueSolutionTest.h"
#include "Utility/HelpFunc.h"
#include <OpenMesh/Core/IO/MeshIO.hh>
#include <filesystem>
using std::cout;
using std::endl;
AbstractSearch::AbstractSearch(AbstractSearchInfo* _info)
{
	info_ = _info;
}

double AbstractSearch::Optimize()
{
    // https://www.alglib.net/derivative-free-optimization/differential-evolution.php
    // https://www.alglib.net/translator/man/manual.cpp.html#example_mindf_gdemo_auto

    // initial setting
    Eigen::VectorXd x;
    info_->GetInitialX(x);

    //x_Optimize_ = x; // debug

	double initial_f = info_->UniqueSolutionMeasure();
    cout << "initial UniqueSolutionMeasure: " << initial_f << endl;

    int num_variable = info_->GetParameterNum();
    alglib::real_1d_array x_initial;
    x_initial.setlength(num_variable);
    for (int i = 0; i < num_variable; ++i)
    {
        x_initial[i] = x[i];
    }

    // tuning parameters
    alglib::ae_int_t maxits = 500;//1;// 
    alglib::ae_int_t population_size =10 * num_variable; // 100 * num_variable; //4;//  //   // default is 10*N
    double stoping_eps_f = 0.00001; //1;
    //double rho1 = 100000;// coefficient for L1 penalty
    //double rho2 = 0;// coefficient for L2 penalty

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
        box_constraint_lower[i] = -M_PI / 2.0;
        box_constraint_upper[i] = M_PI / 2.0;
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
    
    //alglib::real_1d_array nl;
    //nl.setlength(GetNumEqualityConstraints() + GetNumInequalityConstraints());
    //for (int iEq = 1; iEq < GetNumEqualityConstraints(); ++iEq)
    //{
    //    nl[iEq] = 0.0;
    //}
    //for (int iIneq = 0; iIneq < GetNumInequalityConstraints(); ++iIneq)
    //{
    //    nl[iIneq + GetNumEqualityConstraints()] = -std::numeric_limits<double>::infinity();
    //}
    //alglib::real_1d_array nu;
    //nu.setlength(GetNumEqualityConstraints() + GetNumInequalityConstraints());
    //for (int iConstraint = 0; iConstraint < GetNumEqualityConstraints() + GetNumInequalityConstraints(); ++iConstraint)
    //{
    //    nu[iConstraint] = 0.0;
    //}

    //alglib::mindfsetnlc2(state, nl, nu);
    //alglib::mindfsetgdemopenalty(state, rho1, rho2);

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
    WrapperAlglibFunction::broker_AbstractSearchFunction =
        std::bind(&AbstractSearch::ObjectiveFunction, this,
            std::placeholders::_1, std::placeholders::_2, std::placeholders::_3);
    alglib::mindfoptimize(state, WrapperAlglibFunction::wrapper_AbstractSearchFunction);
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

    info_->UpdateContact(x_optimal_eigen);
    double optimal_f = info_->UniqueSolutionMeasure();

    if (optimal_f != rep.f)
    {
        cout << "ERROR Optimal objective function value is not consistent with the value computed by the function, error = " << abs(optimal_f - rep.f) << endl;
        cout << "rep.f = " << rep.f << ", optimal_f = " << optimal_f << endl;
    }

    return rep.f;
}

void AbstractSearch::ObjectiveFunction(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr)
{
    Eigen::VectorXd x(_x.length());
    for (int iDof = 0; iDof < _x.length(); ++iDof)
    {
        x[iDof] = _x[iDof];
        if (std::isnan(x[iDof])) {
            cout << "x[" << iDof << "] is NaN" << endl;
        }
    }
    info_->UpdateContact(x);

    // ------------------ Objective function -----------------------------------

    double f_objective = info_->UniqueSolutionMeasure();
    cout << "f_objective = " << f_objective << " ";
    if (std::isnan(f_objective)) {
        cout << "f_objective returned NaN" << endl;
    }
    if (std::isinf(f_objective)) {
        cout << "f_objective returned Inf" << endl;
    }

	//cout << "_f length = " << _f.length() << endl;
    _f[0] = f_objective;


    if (_f[0] < 1e-8) {
		passed_contacts_.push_back(*info_->GetContact());
	}
}
