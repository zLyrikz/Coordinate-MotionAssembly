//
// Created by ziqwang on 04.04.20.
//


#include "InterlockingSolver_Clp.h"
#include "tbb/tbb.h"
#include <Eigen/SparseQR>

#include "ClpInterior.hpp"
#include "ClpSimplex.hpp"
#include "ClpCholeskyDense.hpp"
using std::cout;
using std::endl;

template<typename Scalar>
void InterlockingSolver_Clp<Scalar>::SetTolerance(double _lp_tolerance, double _tolerance_t, double _rank_tolerance)
{
    lp_tolerance_ = _lp_tolerance;
    tolerance_t_ = _tolerance_t;
    rank_tolerance_ = _rank_tolerance;
}

template<typename Scalar>
bool InterlockingSolver_Clp<Scalar>::isTranslationalInterlocking(InterlockingSolver_Clp::pInterlockingData &data) {
    vector<EigenTriple> tris;
    Eigen::Vector2i size;

    InterlockingSolver<Scalar>::computeTranslationalInterlockingMatrix(tris, size);

    if (!checkSpecialCase(data, tris, false, size)) {
        return false;
    }

    int num_var = size[1];
    InterlockingSolver<Scalar>::appendAuxiliaryVariables(tris, size);
    InterlockingSolver<Scalar>::appendMergeConstraints(tris, size, false);

    return solve(data, tris, false, size[0], size[1], num_var);
}

template<typename Scalar>
bool InterlockingSolver_Clp<Scalar>::isTranslationalInterlocking_2D(pInterlockingData& data)
{
    vector<EigenTriple> tris;
    Eigen::Vector2i size;

    InterlockingSolver<Scalar>::computeTranslationalInterlockingMatrix_2D(tris, size);

    if (!checkSpecialCase(data, tris, false, size, true)) {
        return false;
    }

    int num_var = size[1];
    InterlockingSolver<Scalar>::appendAuxiliaryVariables(tris, size);
    //InterlockingSolver<Scalar>::appendMergeConstraints(tris, size, false);

    return solve(data, tris, false, size[0], size[1], num_var, true);
}

template<typename Scalar>
bool InterlockingSolver_Clp<Scalar>::isRotationalInterlocking(InterlockingSolver_Clp::pInterlockingData &data) {
    vector<EigenTriple> tris;
    Eigen::Vector2i size;

    InterlockingSolver<Scalar>::computeRotationalInterlockingMatrix(tris, size);

//    std::cout << "special case" << std::endl;
    if (!checkSpecialCase(data, tris, true, size)) {
        return false;
    }

    // Ignore this for lpopt - Enlarging the matrix
    int num_var = size[1];
    InterlockingSolver<Scalar>::appendAuxiliaryVariables(tris, size);
    InterlockingSolver<Scalar>::appendMergeConstraints(tris, size, true);

//    std::cout << "solve" << std::endl;
    return solve(data, tris, true, size[0], size[1], num_var);
}

template<typename Scalar>
bool InterlockingSolver_Clp<Scalar>::isRotationalInterlocking_2D(InterlockingSolver_Clp::pInterlockingData& data)
{
    vector<EigenTriple> tris;
    Eigen::Vector2i size;

    InterlockingSolver<Scalar>::computeRotationalInterlockingMatrix_2D(tris, size);

    //    std::cout << "special case" << std::endl;
    if (!checkSpecialCase(data, tris, true, size, true)) {
        return false;
    }

    // Ignore this for lpopt - Enlarging the matrix
    int num_var = size[1];
    InterlockingSolver<Scalar>::appendAuxiliaryVariables(tris, size);
    //InterlockingSolver<Scalar>::appendMergeConstraints(tris, size, true);

    //    std::cout << "solve" << std::endl;
    return solve(data, tris, true, size[0], size[1], num_var, true);
}

template<typename Scalar>
bool InterlockingSolver_Clp<Scalar>::checkSpecialCase(pInterlockingData &data,
                                                      vector<EigenTriple> copy_tris,
                                                      bool rotationalInterlockingCheck,
                                                      Eigen::Vector2i copy_size,
                                                      bool _is_2D) {
    // return true -> further solve LP to check interlocking, return false -> NOT interlocking

    if (!_is_2D)
    {
        InterlockingSolver<Scalar>::appendMergeConstraints(copy_tris, copy_size, rotationalInterlockingCheck);
    }

    //// Yukun: I think it should return false here. Because in this case, rank <= row_num < col_num, so BY=0 must have non-zero solution, let alone BY>=0
    //if (copy_size[0] < copy_size[1])
    //{
    //    return false;// TODO keep an eye on it: whether modify from true to false brings any trouble
    //}

    EigenSpMat A(copy_size[0], copy_size[1]);
    A.setFromTriplets(copy_tris.begin(), copy_tris.end());

    Eigen::SparseQR<Eigen::SparseMatrix<double>,
            Eigen::COLAMDOrdering<int> > solver;
    solver.setPivotThreshold(rank_tolerance_);
    solver.compute(A.transpose());

    if (A.cols() - solver.rank() == 0) {
        //cout << "interlocking matrix rank is full" << endl;
        return true;
    } else {
        Eigen::VectorXd solution = Eigen::MatrixXd(solver.matrixQ()).rightCols(A.cols() - solver.rank()).col(0);
        cout << "interlocking matrix rank is not full, so non-zero solution surely exists, no need LP solve" << endl;
        std::cout << "||A * x||: " << (A * solution).norm() << ", ||x||: " << solution.norm() << std::endl;
        unpackSolution(data, rotationalInterlockingCheck, solution.data(), copy_size[1], _is_2D);
        return false;
    }
    return true;
}

template<typename Scalar>
bool InterlockingSolver_Clp<Scalar>::solve(InterlockingSolver_Clp::pInterlockingData &data, vector<EigenTriple> &tris,
                                           bool rotationalInterlockingCheck,
                                           int num_row,
                                           int num_col,
                                           int num_var,
                                           bool _is_2D) const {

    //Problem definition
    //tris is equal to a sparse matrix A, which size is [num_row x num_col]
    //our variables are [x, t], a row vector.
    //x: (size: num_var) is the instant translational and rotational velocity.
    //t: (size: num_col - num_var) is the auxiliary variable.
    //the optimization is formulated as:
    //              min \sum_{i = 0}^{num_row} -t_i
    //  s.t.            A[x, t] >= 0
    //                  1 >= t >= 0
    //                    x \in R
    // Ideally if the structure is interlocking, the objective value should be zero.
    // In practice, due to numerical error, we have to allow a small tolerance for the objective value.


    EigenSpMat spatMat(num_row, num_col);
    spatMat.setFromTriplets(tris.begin(), tris.end());

    //cout << "spatMat " << spatMat.rows() << " " << spatMat.cols() << " " << spatMat.nonZeros() << endl;
    //cout << spatMat << endl;

    CoinPackedMatrix matrix(true, num_row, num_col, spatMat.nonZeros(), spatMat.valuePtr(), spatMat.innerIndexPtr(),
                            spatMat.outerIndexPtr(), spatMat.innerNonZeroPtr());

    // boundaries for rows and colums values

    double *objective = new double[num_col];
    double *rowLower = new double[num_row];
    double *rowUpper = new double[num_row];
    double *colLower = new double[num_col];
    double *colUpper = new double[num_col];

    //objects
    for (size_t id = 0; id < num_col; id++) {
        if (id < num_var)
            objective[id] = 0;
        else
            objective[id] = -1;
    }

    //bound
    for (size_t id = 0; id < num_row; id++)
        rowLower[id] = 0;

    for (size_t id = 0; id < num_row; id++)
        rowUpper[id] = 0;// COIN_DBL_MAX;

    for (size_t id = 0; id < num_col; id++) {
        if (id < num_var)
            colLower[id] = -COIN_DBL_MAX;
        else
            colLower[id] = 0;
    }

    for (size_t id = 0; id < num_col; id++) {
        if (id < num_var)
            colUpper[id] = COIN_DBL_MAX;
        else
            colUpper[id] = 1;
    }

    if (type == SIMPLEX) {
        return solveSimplex(data, rotationalInterlockingCheck, num_row, num_col, num_var, matrix, colLower, colUpper, objective, rowLower,
                            rowUpper, _is_2D);
    } else {
        return solveBarrier(data, rotationalInterlockingCheck, num_row, num_col, num_var, matrix, colLower, colUpper, objective, rowLower,
                            rowUpper, _is_2D);
    }
}

template<typename Scalar>
bool InterlockingSolver_Clp<Scalar>::solveSimplex(pInterlockingData &data,
                                                  bool rotationalInterlockingCheck,
                                                  int num_row,
                                                  int num_col,
                                                  int num_var,
                                                  const CoinPackedMatrix &matrix,
                                                  const double *colLower,
                                                  const double *colUpper,
                                                  const double *objective,
                                                  const double *rowLower,
                                                  const double *rowUpper,
                                                  bool _is_2D) const {

    ClpSimplex model(true);
    CoinMessageHandler handler;
    /* Amount of print out:
   0 - none
   1 - minimal
   2 - normal low
   3 - normal high
   4 - verbose
   above that 8,16,32 etc just for selective debug and are for
   printf messages in code
*/
    handler.setLogLevel(0); //set loglevel to zero will silence the solver
    model.passInMessageHandler(&handler);
    model.newLanguage(CoinMessages::us_en);

    // load problem
    model.loadProblem(matrix, colLower, colUpper, objective, rowLower, rowUpper);

    // set tolerance
    // a experiment discovery: if the structure is interlocking,
    // the maximum "t" (the auxiliary variables) is around tolerance * 10
    // the average of the "t" is around tolerance * 5.
    // it is very useful to use these number to check whether structure is interlocking or not.
    //model.setPrimalTolerance(1e-9);
    model.setPrimalTolerance(lp_tolerance_);//For a feasible solution no primal infeasibility, i.e., constraint violation, may exceed this value
    model.setMaximumSeconds(5.0);
    // Solve
    model.primal();

    /* Status of problem:
    0 - optimal
    1 - primal infeasible
    2 - dual infeasible
    3 - stopped on iterations etc
    4 - stopped due to errors
    */
    if (model.status() != 0)
    {
        cout << "WARNING InterlockingSolver_Clp<Scalar>::solveSimplex model solver not find optimal solution" << endl;
        std::cout << "Model status is " << model.status() << std::endl;
    }

    // Solution
    const double target_obj_value = model.rawObjectiveValue();
    double *solution = model.primalColumnSolution();
    double *row_solution = model.primalRowSolution();

    double max_sol = 0;
    double min_sol = MAX_FLOAT;
    for (int id = num_var; id < num_col; id++) {
        max_sol = std::max(solution[id], max_sol);
        min_sol = std::min(solution[id], min_sol);
    }



    unpackSolution(data, rotationalInterlockingCheck, solution, num_var, _is_2D);

    double min_row_sol = MAX_FLOAT;
    double max_row_sol = MIN_FLOAT;
    for (int id = 0; id < num_row; id++) {
        min_row_sol = std::min(row_solution[id], min_row_sol);
        max_row_sol = std::max(row_solution[id], max_row_sol);
    }

    // for debug
    if (max_sol > 1e-5)
    {
        cout << "Solution is" << endl;
        for (int id = 0; id < num_var; id++) {
            cout << solution[id] << " ";
        }
        cout << endl;
    }

    //std::cout << "Deadlock Test Info:\t min_row(BY-t):\t" << min_row_sol; //should be around zero
    //std::cout << "\t max_row(BY-t):\t" << max_row_sol; //should be around zero
    //std::cout << ",\t max_t:\t" << max_sol; //interlocking if max_t is around zero
    //std::cout << ",\t min_t:\t" << min_sol; 
    //std::cout << ",\t average_t:\t" << -target_obj_value / num_row << std::endl;//interlocking if average_t is around zero
    if (max_sol < tolerance_t_/*5e-6*/) {
        return true;
    } else {
        return false;
    }
}

template<typename Scalar>
bool InterlockingSolver_Clp<Scalar>::solveBarrier(pInterlockingData &data,
                                                  bool rotationalInterlockingCheck,
                                                  int num_row,
                                                  int num_col,
                                                  int num_var,
                                                  const CoinPackedMatrix &matrix,
                                                  const double *colLower,
                                                  const double *colUpper,
                                                  const double *objective,
                                                  const double *rowLower,
                                                  const double *rowUpper,
                                                  bool _is_2D)  const {

    ClpInterior int_model;
    ClpCholeskyDense *cholesky = new ClpCholeskyDense();

    CoinMessageHandler handler;
    handler.setLogLevel(0); //set loglevel to zero will silence the solver
    int_model.passInMessageHandler(&handler);
    int_model.newLanguage(CoinMessages::us_en);

    int_model.loadProblem(matrix, colLower, colUpper, objective, rowLower, rowUpper);
    int_model.setCholesky(cholesky);

    int_model.setPrimalTolerance(lp_tolerance_);

    int_model.primalDual();

    /** Status of problem:
    -1 - unknown e.g. before solve or if postSolve says not optimal
    0 - optimal
    1 - primal infeasible
    2 - dual infeasible
    3 - stopped on iterations or time
    4 - stopped due to errors
    5 - stopped by event handler (virtual int ClpEventHandler::event())
*/
    if (int_model.status() != 0)
    {
        cout << "WARNING InterlockingSolver_Clp<Scalar>::solveBarrier model solver not find optimal solution" << endl;
        std::cout << "Model status is " << int_model.status() << std::endl;
    }

    // Solution
    const double target_obj_value = int_model.rawObjectiveValue();
    double *solution = int_model.primalColumnSolution();
    double max_sol = 0;
    for (int id = num_var; id < num_col; id++) {
        max_sol = std::max(solution[id], max_sol);
    }

    unpackSolution(data, rotationalInterlockingCheck, solution, num_var, _is_2D);

    //verify solution

    double *row_solution = int_model.primalRowSolution();

    double min_row_sol = MAX_FLOAT;
    for (int id = 0; id < num_row; id++) {
        min_row_sol = std::min(row_solution[id], min_row_sol);
    }

    std::cout << "min_row:\t" << min_row_sol; //should be around zero
    std::cout << ",\tmax_t:\t" << std::abs(max_sol); //interlocking if max_t is around zero
    std::cout << ",\taverage_t:\t" << std::abs(target_obj_value) / num_row << std::endl;//interlocking if average_t is around zero
    if (max_sol < tolerance_t_/*5e-6*/) {
        return true;
    } else {
        return false;
    }
}

template<typename Scalar>
void InterlockingSolver_Clp<Scalar>::unpackSolution(InterlockingSolver_Clp::pInterlockingData &data,
                                                    bool rotationalInterlockingCheck,
                                                    const double *solution,
                                                    int num_var, bool _is_2D) const {
    data = make_shared<typename InterlockingSolver<Scalar>::InterlockingData>();
    for (pContactGraphNode node: graph->nodes) {
        Vector3 trans(0, 0, 0);
        Vector3 rotate(0, 0, 0);
        Vector3 center(0.0, 0.0, 0.0);
        if (!is_centroid_origin_)
        {
            center = node->centroid;
        }
        if (node->dynamicID != -1) {
            if (rotationalInterlockingCheck) {
                if (!_is_2D) //3D
                {
                    trans = Vector3(solution[node->dynamicID * 6],
                        solution[node->dynamicID * 6 + 1],
                        solution[node->dynamicID * 6 + 2]);
                    rotate = Vector3(solution[node->dynamicID * 6 + 3], // TODO keep an eye here: NOTE originally, it multiply -1 (Not sure why do they do that)
                        solution[node->dynamicID * 6 + 4],
                        solution[node->dynamicID * 6 + 5]);
                }
                else // 2D
                {
                    trans = Vector3(solution[node->dynamicID * 3], solution[node->dynamicID * 3 + 1], 0.0);
                    rotate = Vector3(0.0, 0.0, solution[node->dynamicID * 3 + 2]);
                }
            } else {
                
                if (!_is_2D) //3D
                {
                    trans = Vector3(solution[node->dynamicID * 3],
                        solution[node->dynamicID * 3 + 1],
                        solution[node->dynamicID * 3 + 2]);
                }
                else
                {
                    trans = Vector3(solution[node->dynamicID * 2],solution[node->dynamicID * 2 + 1], 0.0);
                }
            }
        }

        data->traslation.push_back(trans);
        data->rotation.push_back(rotate);
        data->center.push_back(center);

//        std::cout << node->staticID << ":" << trans.transpose() << ", " << rotate.transpose() << std::endl;
    }
}

void TemporaryFunction_InterlockingSolver_Clp ()
{
    InterlockingSolver_Clp<double> solver(nullptr);
}