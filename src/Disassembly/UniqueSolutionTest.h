#pragma once
#include "ContactGraph.h"
#include "Render/RenderElements.h"
#include <Eigen/Core>
#include <Eigen/SparseCore>
#include <vector>
using std::vector;


// check whether BY>=0 has unique solution Y^*
// B: matrix_
// Y^*: tested_velocity_
// 
// input B by 
//		1.triplet and size 
// or	2.ContactGraph 
class UniqueSolutionTest
{
public:
	typedef Eigen::Triplet<double>  EigenTriple;
	typedef Eigen::SparseMatrix<double, Eigen::ColMajor>  EigenSpMat;
	typedef shared_ptr<ContactGraph<double>> pContactGraph;

public:
	UniqueSolutionTest(const Eigen::VectorXd& _tested_velocity, const vector<EigenTriple>& _matrix_triplet, const Eigen::Vector2i& _matrix_size, double _tolerance, bool _is_translation_only = false);
	UniqueSolutionTest(const Eigen::VectorXd& _tested_velocity, pContactGraph _graph, bool _is_2D, double _tolerance, bool _is_translation_only = false);
	~UniqueSolutionTest();

	void SetTestedVelocity(const Eigen::VectorXd& _tested_velocity);

	// two methods to test
	bool IsUniqueSolution_ConvexHull();// not implemented
	bool IsUniqueSolution_LinearProgram(double _lp_tolerance, double _tolerance_t, double _rank_tolerance, bool _log_info = false);

	// copy from IsUniqueSolution_LinearProgram, return the value of the linear program
	// output -1 if the tested velocity is not a solution
	//         0 if the solution is not unique
	// 		   1 if the solution is unique, the value is the value of the linear program
	int LinearProgramValue(double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double& _value, 
		Eigen::VectorXd* _another_tested_velocity = nullptr, bool _log_info = false, bool _ignore_row_greater = false, RenderElements* _render = nullptr);

private:
	void SetMatrix(const vector<EigenTriple>& _matrix_triplet, const Eigen::Vector2i& _matrix_size);

	void ComputeRowValue(bool _log_info = false, RenderElements* _render = nullptr);


private:
	double tolerance_;// value < tolerance_ is considered as 0
	const Eigen::VectorXd* tested_velocity_;

	bool is_translation_only_; // if true, only translation is tested, no rotation

	vector<EigenTriple> matrix_triplet_;
	Eigen::Vector2i matrix_size_;
	EigenSpMat matrix_;

	vector<int> row_greater_;// the row index of the matrix that is greater than 0
	vector<int> row_less_;// the row index of the matrix that is less than 0
	vector<int> row_equal_;// the row index of the matrix that is equal to 0

public:
	// for debug
	pContactGraph graph_;
	vector<Vector3d> row_less_vertices_;

};

