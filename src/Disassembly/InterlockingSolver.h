//
// Created by ziqwang on 2019-12-10.
//

#ifndef TOPOLITE_INTERLOCKINGSOLVER_H
#define TOPOLITE_INTERLOCKINGSOLVER_H
#include <Eigen/Sparse>
#include <Eigen/SparseCore>
#include <Eigen/Dense>
#include "ContactGraph.h"
//#include "Utility/TopoObject.h"

using std::string;
using std::map;
using std::vector;
using std::shared_ptr;


template<typename Scalar>
class InterlockingSolver{
public:
    typedef Matrix<double, 3, 1> Vector3;
    typedef Matrix<double, 1, 2> RowVector2;
    typedef Matrix<double, 1, 4> RowVector4;
    typedef Eigen::SparseMatrix<double, Eigen::ColMajor>  EigenSpMat;
    typedef Eigen::Triplet<double>  EigenTriple;
    typedef std::vector<Vector3,Eigen::aligned_allocator<Vector3>> stdvec_Vector3;
    typedef shared_ptr<VPoint<Scalar>> pVertex;
    typedef weak_ptr<ContactGraphNode<Scalar>> wpContactGraphNode;

public:

    struct InterlockingData{
        stdvec_Vector3 traslation;  // translation velocity
        stdvec_Vector3 rotation;    // rotation velocity
        stdvec_Vector3 center;      // rotational center
    };

    struct EquilibriumData{
        stdvec_Vector3 force;
        stdvec_Vector3 torque;
        stdvec_Vector3 contact_points;
        vector<pairIJ> partIJ;
    };

public:

    shared_ptr<ContactGraph<Scalar>> graph;

protected:

    bool is_centroid_origin_;// true iff set all nodes centroid to origin of the global frame

public:

    InterlockingSolver(shared_ptr<ContactGraph<Scalar>> _graph, bool _is_centroid_origin = false)
    {
        graph = _graph;
        is_centroid_origin_ = _is_centroid_origin;
    }


protected:

    /*************************************************
    *      Building block for the Interlocking Matrix
    *************************************************/

    void get_force_from_norm_fric(Vector3    n,    Vector3   u,  Vector3   v,
                                  RowVector2    &fkx, RowVector2 &fky, RowVector2 &fkz) const;

    void get_force_from_norm_fric(Vector3    n,    Vector3   u,  Vector3   v,
                                  RowVector4    &fkx, RowVector4 &fky, RowVector4 &fkz) const;

    void get_moment_from_norm_fric_vertex(Vector3 n,   Vector3 u,   Vector3 v, Vector3 r,
                                          RowVector2 &mx, RowVector2 &my, RowVector2 &mz) const;

    void get_moment_from_norm_fric_vertex(Vector3 n,   Vector3 u,   Vector3 v, Vector3 r,
                                          RowVector4 &mx, RowVector4 &my, RowVector4 &mz) const;

    // TODO WARNING!!!! check if centroid is set at origin!!!!!!!! because this previous implementation set different centroid for different nodes!!!!!!
    void get_A_j_k(int partID, int edgeID, Eigen::MatrixXd &Ajk, bool withFriction = false) const;

public:

    /*************************************************
    *           Compute Interlocking Matrix
    *************************************************/

    void computeEquilibriumMatrix(Eigen::MatrixXd &mat, bool withFriction = false) const;

    Scalar computeEquilibriumMatrixConditonalNumber() const;

    void computeTranslationalInterlockingMatrix(vector<EigenTriple>& tri, Eigen::Vector2i& size) const;
    void computeTranslationalInterlockingMatrix_2D(vector<EigenTriple> &tri, Eigen::Vector2i &size) const;

    // used to compute A; boundary part(dynamic_ID=-1) is not added to column of A
    // part in column position is based on its dynamic_ID
    void computeRotationalInterlockingMatrix(vector<EigenTriple>& tri, Eigen::Vector2i& size) const;     
    // matrix column related to translation.z and rotation.x, .y is not added
    void computeRotationalInterlockingMatrix_2D(vector<EigenTriple>& tri, Eigen::Vector2i& size) const;     

    void computeRotationalInterlockingMatrixDense(Eigen::MatrixXd &mat) const;                            // used to compute A

    void computeTranslationalInterlockingMatrixDense(Eigen::MatrixXd &mat) const;

    void computeRotationalInterlockingMatrixSparse(EigenSpMat &mat) const;

    void appendAuxiliaryVariables(vector<EigenTriple> &tri, Eigen::Vector2i &size) const;

    void appendMergeConstraints(vector<EigenTriple> &tri, Eigen::Vector2i &size, bool isRotation) const;

public:

    /*************************************************
    *           Interlocking Test
    *************************************************/

    virtual bool isTranslationalInterlocking(shared_ptr<InterlockingData>& data) { return  true; }
    virtual bool isTranslationalInterlocking_2D(shared_ptr<InterlockingData> &data){ return  true;}

    virtual bool isRotationalInterlocking(shared_ptr<InterlockingData>& data) { return  true; }
    virtual bool isRotationalInterlocking_2D(shared_ptr<InterlockingData> &data){ return  true;}

    virtual bool isEquilibrium(Vector3 gravity, shared_ptr<EquilibriumData> &data){ return  true;}
};

#endif //TOPOLITE_INTERLOCKINGSOLVER_H
