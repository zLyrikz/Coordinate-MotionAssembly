//
// Created by ziqwang on 04.04.20.
//

#ifndef TOPOLITE_INTERLOCKINGSOLVER_CLP_H
#define TOPOLITE_INTERLOCKINGSOLVER_CLP_H

#include "InterlockingSolver.h"
#include "ClpSimplex.hpp"
#include "CoinHelperFunctions.hpp"

enum CLP_SOLVER_TYPE{
    SIMPLEX,
    BARRIER
};

// a easier documentation than CLP's own https://guide.coap.online/solvers/list/CLP.html#introduction

template <typename Scalar>
class InterlockingSolver_Clp : public InterlockingSolver<Scalar>{
public:
    typedef shared_ptr<typename InterlockingSolver<Scalar>::InterlockingData> pInterlockingData;
    typedef Eigen::SparseMatrix<Scalar, Eigen::ColMajor>  EigenSpMat;
    typedef Eigen::Triplet<Scalar>  EigenTriple;
    typedef shared_ptr<ContactGraph<Scalar>> pContactGraph;
    typedef shared_ptr<ContactGraphNode<Scalar>> pContactGraphNode;
    using InterlockingSolver<Scalar>::graph;
    typedef Matrix<Scalar, 3, 1> Vector3;

    CLP_SOLVER_TYPE type;

public:
    InterlockingSolver_Clp(pContactGraph _graph,          
            CLP_SOLVER_TYPE _type = SIMPLEX, bool _is_centroid_origin = false): InterlockingSolver<Scalar>::InterlockingSolver(_graph, _is_centroid_origin), type(_type)
    {
        SetTolerance(1e-5, 1e-4, 1e-5);//default tolerance
    }

    // About tolerance
    // 1. linear program solver lp_tolerance; 2. regard t as 0 when t < some tolerance_t; 3. rank computation pivot rank_tolerance
    void SetTolerance(double _lp_tolerance, double _tolerance_t, double _rank_tolerance);

public:


    bool isTranslationalInterlocking(pInterlockingData& data);
    bool isTranslationalInterlocking_2D(pInterlockingData &data);

    bool isRotationalInterlocking(pInterlockingData& data);
    bool isRotationalInterlocking_2D(pInterlockingData &data);// do not merge nodes in this case

    bool checkSpecialCase(pInterlockingData &data,
                          vector<EigenTriple> copy_tris,
                          bool rotationalInterlockingCheck,
                          Eigen::Vector2i copy_size,
                          bool _is_2D = false);

    bool solve(pInterlockingData &data,
            vector<EigenTriple> &tris,
            bool rotationalInterlockingCheck,
            int num_row,
            int num_col,
            int num_var,
            bool _is_2D = false) const;

    bool solveSimplex(pInterlockingData &data,
               bool rotationalInterlockingCheck,
               int num_row,
               int num_col,
               int num_var,
               const CoinPackedMatrix& matrix,
               const double *colLower,
               const double *colUpper,
               const double *objective,
               const double *rowLower,
               const double *rowUpper,
               bool _is_2D = false) const;

    bool solveBarrier(pInterlockingData &data,
                      bool rotationalInterlockingCheck,
                      int num_row,
                      int num_col,
                      int num_var,
                      const CoinPackedMatrix& matrix,
                      const double *colLower,
                      const double *colUpper,
                      const double *objective,
                      const double *rowLower,
                      const double *rowUpper,
                      bool _is_2D = false) const;

    void unpackSolution(InterlockingSolver_Clp::pInterlockingData& data, bool rotationalInterlockingCheck, const double *solution, int num_var, bool _is_2D = false) const;

private:
    double lp_tolerance_;
    double tolerance_t_;
    double rank_tolerance_;
};

#endif //TOPOLITE_INTERLOCKINGSOLVER_CLP_H



