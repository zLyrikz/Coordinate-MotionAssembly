#include "UniqueSolutionTest.h"
#include "InterlockingSolver.h"

#include "ClpInterior.hpp"
#include "ClpSimplex.hpp"
#include "ClpCholeskyDense.hpp"
#include <Eigen/QR>
#include <iostream>
using std::cout;
using std::endl;
UniqueSolutionTest::UniqueSolutionTest(const Eigen::VectorXd& _tested_velocity, const vector<EigenTriple>& _matrix_triplet, const Eigen::Vector2i& _matrix_size, double _tolerance, bool _is_translation_only)
{
	tolerance_ = _tolerance;
	matrix_triplet_ = _matrix_triplet;
	matrix_size_ = _matrix_size;
	SetTestedVelocity(_tested_velocity);

	is_translation_only_ = _is_translation_only;

	//matrix_.resize(_matrix_size.x(), _matrix_size.y());
	//matrix_.data().squeeze();
	//matrix_.setFromTriplets(_matrix_triplet.begin(), _matrix_triplet.end());
	SetMatrix(matrix_triplet_, matrix_size_);
}

UniqueSolutionTest::UniqueSolutionTest(const Eigen::VectorXd& _tested_velocity, pContactGraph _graph, bool _is_2D, double _tolerance, bool _is_translation_only)
{
	tolerance_ = _tolerance;
	SetTestedVelocity(_tested_velocity);

	is_translation_only_ = _is_translation_only;

	// find conatct matrix B
	InterlockingSolver<double> find_B(_graph);
	//vector<EigenTriple> matrix_triplet;
	//Eigen::Vector2i matrix_size;
	if (_is_2D)
	{
		if (!is_translation_only_)
		{
			find_B.computeRotationalInterlockingMatrix_2D(matrix_triplet_, matrix_size_);
		}
		else
		{
			find_B.computeTranslationalInterlockingMatrix_2D(matrix_triplet_, matrix_size_);
		}
	}
	else
	{
		if (!is_translation_only_)
		{
			find_B.computeRotationalInterlockingMatrix(matrix_triplet_, matrix_size_);
		}
		else
		{
			find_B.computeTranslationalInterlockingMatrix(matrix_triplet_, matrix_size_);
		}
	}

	SetMatrix(matrix_triplet_, matrix_size_);

	// for debug use
	graph_ = _graph;
}

UniqueSolutionTest::~UniqueSolutionTest()
{
}

void UniqueSolutionTest::SetTestedVelocity(const Eigen::VectorXd& _tested_velocity)
{
	tested_velocity_ = &_tested_velocity;
}

bool UniqueSolutionTest::IsUniqueSolution_ConvexHull()
{
	// ==============================================================================================================
	// 1. compute the row value of the matrix
	// ==============================================================================================================
	ComputeRowValue();

	const int& n = matrix_.cols();
	if (row_equal_.size() < n || row_less_.size() > 0 || row_greater_.size() < 1)
	{
		return false;
	}

	// ==============================================================================================================
	// 2. compute an orthonormal  basis of the space orthogonal to the tested_velocity
	// ===============================================================================================================
	// regard tested_velocity as a row matrix, (https://en.wikipedia.org/wiki/Kernel_(linear_algebra) The row space of a matrix)
	// this is equivalent to compute the orthonormal basis of the kernel of tested_velocity 
	// method from https://stackoverflow.com/questions/44675143/c-eigencompute-the-orthonormal-basis-for-the-null-space
	Eigen::CompleteOrthogonalDecomposition<Eigen::MatrixXd> cod;// check this decomposition here https://eigen.tuxfamily.org/dox/classEigen_1_1CompleteOrthogonalDecomposition.html
	Eigen::MatrixXd tested_velocity_transpose = tested_velocity_->transpose();// matrix 1xn
	cod.compute(tested_velocity_transpose);
	unsigned rk = cod.rank();
	if (rk != 1)
	{
		cout << "!!!!!!!!!!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!!!!!!!!!!!!!!! UniqueSolutionTest::IsUniqueSolution: tested_velocity computed as rank != 1, computed as rank = " << rk << endl;
	}
	Eigen::MatrixXd P = cod.colsPermutation();//size nxn
	Eigen::MatrixXd V = cod.matrixZ().transpose();//size  nxn
	Eigen::MatrixXd Kernel_basis = P * V.block(0, rk, V.rows(), V.cols() - rk);//size  nx(n-1); each column is a orthonormal basis of the kernel of tested_velocity
	Eigen::MatrixXd Kernel_basis_transpose = Kernel_basis.transpose();//size (n-1)x n; each row is a orthonormal basis of the kernel of tested_velocity

	// ============================================================================================================
	// 3. compute the coordinate of the row vector under the basis of the kernel space
	// ============================================================================================================
	vector<Eigen::VectorXd> row_equal_coordinates(row_equal_.size());//VectorXd row size = n-1
	for (int i = 0; i < row_equal_.size(); ++i)
	{
		const int& row_index = row_equal_[i];
		Eigen::VectorXd row_vector = matrix_.row(row_index).transpose();
		Eigen::VectorXd coordinate = Kernel_basis_transpose * row_vector;// size = n-1
		row_equal_coordinates[i] = coordinate;
		//cout << "row_equal_coordinates[" << i << "] = " << row_equal_coordinates[i].transpose() << endl;
	}

	// ============================================================================================================
	// 4. check deadlock
	//  method 1: too slow, and memorary not enough, 0 in interior(Conv(row_equal_coordinates))
	//  method 2: Same as InterlockingSolver_Clp<Scalar>::isRotationalInterlocking
	// ====================================================================================================
	bool is_unique = false;

	//int size = 9;
	cout << "row_equal_coordinates.size() = " << row_equal_coordinates.size() << endl;
	cout << "row_equal_coordinates[0].size() = " << row_equal_coordinates[0].size() << endl;
	cout << "(n-1)=" << n - 1 << endl;
	Eigen::VectorXd zero = Eigen::VectorXd::Zero(n - 1);
	//bool signed_distance = signed_distance_to_convex_hull(row_equal_coordinates, zero);
	bool signed_distance = 0.0;

	//Eigen::VectorXd zero = Eigen::VectorXd::Zero(size);
	//vector<Eigen::VectorXd> row_stest{ Eigen::VectorXd::Random(size), Eigen::VectorXd::Random(size) ,Eigen::VectorXd::Random(size) ,Eigen::VectorXd::Random(size) ,Eigen::VectorXd::Random(size) ,Eigen::VectorXd::Random(size),
	//Eigen::VectorXd::Random(size) ,Eigen::VectorXd::Random(size) ,Eigen::VectorXd::Random(size) ,Eigen::VectorXd::Random(size) ,Eigen::VectorXd::Random(size) ,Eigen::VectorXd::Random(size) };
	//cout << "testing start" << endl;
	//bool signed_distance = signed_distance_to_convex_hull(row_stest, zero);
	//cout << "testing end" << endl;

	bool is_inside = false;
	if (signed_distance < -tolerance_)
	{
		is_inside = true;
	}

	is_unique = is_inside;// iff the 0 is inside the convex hull, then the solution is unique


	return is_unique;
}

bool UniqueSolutionTest::IsUniqueSolution_LinearProgram(double _lp_tolerance, double _tolerance_t, double _rank_tolerance, bool _log_info)
{
	// ==============================================================================================================
	// 1. compute the row value of the matrix
	// ==============================================================================================================
	ComputeRowValue(_log_info);

	const int& n = matrix_.cols();
	//if (row_equal_.size() < n || row_less_.size() > 0 || row_greater_.size() < 1)
	//{
	//	return false;
	//}
	if (row_equal_.size() < n)
	{
		if (_log_info)
		{
			cout << "UniqueSolutionTest::IsUniqueSolution_LinearProgram: row_equal_.size() < n, row_equal_.size() = " << row_equal_.size() << ", n = " << n << ", matrix row num = " << matrix_.rows() << endl;
		}
		return false;
	}
	if (row_less_.size() > 0)
	{
		if (_log_info)
		{
			cout << "UniqueSolutionTest::IsUniqueSolution_LinearProgram: row_less_.size() > 0, row_less_.size() = " << row_less_.size() << ", matrix row num = " << matrix_.rows() << endl;
		}
		return false;
	}
	if (row_greater_.size() < 1)
	{
		if (_log_info)
		{
			cout << "UniqueSolutionTest::IsUniqueSolution_LinearProgram: row_greater_.size() < 1, row_greater_.size() = " << row_greater_.size() << ", matrix row num = " << matrix_.rows() << endl;
		}
		return false;
	}


	// ==============================================================================================================
	// 2. compute an basis of the space orthogonal to the tested_velocity
	// we try to make the basis sparse vectors
	// solve Y^* X =0, the solution space is the orthogonal space (Y^* i.e. _tested_velocity)
	// ===============================================================================================================
	// find one value in _tested_velocity that is not 0
	int non_zero_index = -1;
	double non_zero_value = 0;
	for (int i = 0; i < matrix_.cols(); ++i)
	{
		if (abs((*tested_velocity_)[i]) > tolerance_)
		{
			non_zero_index = i;
			non_zero_value = (*tested_velocity_)[i];
			break;
		}
	}
	if (non_zero_index == -1)
	{
		cout << "!!!!!!!!!!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!!!!!!!!!!!!!!! UniqueSolutionTest::IsUniqueSolution_LinearProgram: tested_velocity computed as all zero" << endl;
		return false;
	}
	// build a matrix of the basis, each column is a basis vector
	// matrix size is nx(n-1)
	vector<EigenTriple> basis_triplet;
	for (int iRow = 0; iRow < n; ++iRow)
	{
		// each basis satisfy Y^* X =0
		// we construct basis: 1 at the row iRow, and - tested_velocity[iRow] / non_zero_value at the row non_zero_index
		// when iRow == non_zero_index, it's not a basis we skip it
		int basis_index = -1;
		if (iRow < non_zero_index)
		{
			basis_index = iRow;
		}
		else if (iRow > non_zero_index)
		{
			basis_index = iRow - 1;
		}
		else
		{
			continue;
		}

		basis_triplet.push_back(EigenTriple(iRow, basis_index, 1));
		basis_triplet.push_back(EigenTriple(non_zero_index, basis_index, -(*tested_velocity_)[iRow] / non_zero_value));
	}
	EigenSpMat basis_matrix(n, n - 1);
	basis_matrix.setFromTriplets(basis_triplet.begin(), basis_triplet.end());

	// ============================================================================================================
	// 3. compute the coordinate of the row vector under the basis of the kernel space
	// ============================================================================================================
	int num_row_equal = row_equal_.size();
	EigenSpMat matrix_new_basis(num_row_equal, matrix_.cols() - 1);// size: num_row_equal x (n-1)
	vector<EigenTriple> matrix_new_basis_triplet;
	Eigen::Vector2i matrix_new_basis_size(matrix_new_basis.rows(), matrix_new_basis.cols());
	// solver matrix is matrix_new_basis * Gram matrix of the basis (Gram matrix = basis_matrix.transpose() * basis_matrix)
	EigenSpMat solver_matrix(num_row_equal, matrix_.cols() - 1);// size: num_row_equal x (n-1)
	vector<EigenTriple> solver_matrix_triplet;
	Eigen::Vector2i solver_matrix_size(solver_matrix.rows(), solver_matrix.cols());
	if (1)
	{
		// because we constructed basis: 1 at the row iRow, and - tested_velocity[iRow] / non_zero_value at the row non_zero_index
		// so the coordinate of the row vector = row_vector with the non_zero_index element removed

		EigenSpMat row_equal_matrix(num_row_equal, matrix_.cols());
		vector<EigenTriple> row_equal_matrix_triplet;
		for (int i = 0; i < matrix_.outerSize(); ++i)
		{
			for (EigenSpMat::InnerIterator it(matrix_, i); it; ++it)
			{
				int row = it.row();
				int col = it.col();
				double value = it.value();
				// check whether this row is in row_equal_
				auto new_row = std::find(row_equal_.begin(), row_equal_.end(), row);

				if (new_row != row_equal_.end())
				{
					// find the new row index
					int new_row_index = std::distance(row_equal_.begin(), new_row);
					row_equal_matrix_triplet.push_back(EigenTriple(new_row_index, col, value));
				}
			}
		}
		row_equal_matrix.setFromTriplets(row_equal_matrix_triplet.begin(), row_equal_matrix_triplet.end());

		for (int i = 0; i < row_equal_matrix.outerSize(); ++i)
		{
			// outerSize = number of columns for column-major
			for (EigenSpMat::InnerIterator it(row_equal_matrix, i); it; ++it)
			{
				// inner iterator iterates over the non-zeros of the i-th column
				assert(it.col() == i);
				int row = it.row();
				int col = it.col();
				double value = it.value();
				int new_col = -1;
				if (col < non_zero_index)
				{
					new_col = col;
				}
				else if (col > non_zero_index)
				{
					new_col = col - 1;
				}
				else
				{
					break;// the value at non_zero_index is not needed in the new coordinate, go to next column
				}
				matrix_new_basis_triplet.push_back(EigenTriple(row, new_col, value));
			}
		}
		matrix_new_basis.setFromTriplets(matrix_new_basis_triplet.begin(), matrix_new_basis_triplet.end());

		//// debug check equation: matrix_ = matrix_new_basis * basis_matrix.transpose()
		//EigenSpMat matrix_check = matrix_new_basis * basis_matrix.transpose();
		//double error = (row_equal_matrix - matrix_check).squaredNorm() / double(row_equal_matrix.rows() * row_equal_matrix.cols());//  this is the mean squared error
		//if (error > 1e-6)
		//{
		//	cout << "!!!!!!!!!!!!!!!!!!!!!!!!!!!WARNING!!!!!!!!!!!!!!!!!!!!!!!!!!! UniqueSolutionTest::IsUniqueSolution_LinearProgram: matrix_ != matrix_new_basis * basis_matrix.transpose(), mean squared error = " << error << endl;
		//}

		solver_matrix = matrix_new_basis * basis_matrix.transpose() * basis_matrix;
		// convert the solver_matrix to triplet form
		for (int i = 0; i < solver_matrix.outerSize(); ++i)
		{
			for (EigenSpMat::InnerIterator it(solver_matrix, i); it; ++it)
			{
				solver_matrix_triplet.push_back(EigenTriple(it.row(), it.col(), it.value()));
			}
		}
	}
	else // previous method,  I think this is wrong
	{
		matrix_new_basis = matrix_ * basis_matrix;
		// TODO consider pruned() the numerical small value to zero
		// convert the matrix_new_basis to triplet form
		for (int i = 0; i < matrix_new_basis.outerSize(); ++i)
		{
			for (EigenSpMat::InnerIterator it(matrix_new_basis, i); it; ++it)
			{
				matrix_new_basis_triplet.push_back(EigenTriple(it.row(), it.col(), it.value()));
			}
		}
		//Eigen::Vector2i matrix_new_basis_size(matrix_new_basis.rows(), matrix_new_basis.cols());
	}



	// ============================================================================================================
	// 4. check deadlock
	//  method 1: too slow, and memorary not enough, 0 in interior(Conv(row_equal_coordinates))
	//  method 2: Same as InterlockingSolver_Clp<Scalar>::isRotationalInterlocking
	// ====================================================================================================
	bool is_unique = false;
	// notice that the matrix B to be tested is not the one that should be tested in deadlock test
	// the converted row_equal_coordinates form the matrix to be in the deadlock test
	//

	// deadlock test same as InterlockingSolver_Clp<Scalar>::isRotationalInterlocking
	// 
	// checkSpecialCase
	std::cout << "special case check" << std::endl;
	bool check_special_case = false;
	Eigen::SparseQR<Eigen::SparseMatrix<double>,
		Eigen::COLAMDOrdering<int> > solver;
	solver.setPivotThreshold(_rank_tolerance);
	solver.compute(solver_matrix.transpose());
	if (solver_matrix.cols() - solver.rank() == 0) {
		//cout << "interlocking matrix rank is full" << endl;
		check_special_case = true;
	}
	else {
		Eigen::VectorXd solution = Eigen::MatrixXd(solver.matrixQ()).rightCols(solver_matrix.cols() - solver.rank()).col(0);
		cout << "interlocking matrix rank is not full, so non-zero solution surely exists, no need LP solve" << endl;
		std::cout << "||A * x||: " << (solver_matrix * solution).norm() << ", ||x||: " << solution.norm() << std::endl;
		//unpackSolution(data, rotationalInterlockingCheck, solution.data(), copy_size[1], _is_2D);
		check_special_case = false;
	}
	if (check_special_case == false) {
		cout << "solution is not unique because interlocking matrix rank is not full" << endl;
		is_unique = false;
		return is_unique;
	}

	// appendAuxiliaryVariables
	vector<EigenTriple> appended_matrix_triplet = solver_matrix_triplet;
	Eigen::Vector2i appended_matrix_size = solver_matrix_size;
	int num_var = solver_matrix_size[1];
	int& num_row = appended_matrix_size[0];
	int& num_col = appended_matrix_size[1];
	for (size_t id = 0; id < num_row; id++) {
		appended_matrix_triplet.push_back(EigenTriple(id, num_col + id, -1));
	}
	appended_matrix_size[1] += num_row;

	std::cout << "solve" << std::endl;
	//solve(data, appended_matrix_triplet, true, appended_matrix_size[0], appended_matrix_size[1], num_var, true);*/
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
	spatMat.setFromTriplets(appended_matrix_triplet.begin(), appended_matrix_triplet.end());

	//cout << "spatMat " << spatMat.rows() << " " << spatMat.cols() << " " << spatMat.nonZeros() << endl;
	//cout << spatMat << endl;

	CoinPackedMatrix matrix(true, num_row, num_col, spatMat.nonZeros(), spatMat.valuePtr(), spatMat.innerIndexPtr(),
		spatMat.outerIndexPtr(), spatMat.innerNonZeroPtr());

	// boundaries for rows and colums values

	double* objective = new double[num_col];
	double* rowLower = new double[num_row];
	double* rowUpper = new double[num_row];
	double* colLower = new double[num_col];
	double* colUpper = new double[num_col];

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

	bool simplex_solver = true;
	if (simplex_solver) {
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
		model.setPrimalTolerance(_lp_tolerance);//For a feasible solution no primal infeasibility, i.e., constraint violation, may exceed this value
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
			cout << "WARNING UniqueSolutionTest::IsUniqueSolution model solver not find optimal solution" << endl;
			std::cout << "Model status is " << model.status() << std::endl;
		}

		// Solution
		const double target_obj_value = model.rawObjectiveValue();
		double* solution = model.primalColumnSolution();
		double* row_solution = model.primalRowSolution();

		double max_sol = 0;
		double min_sol = MAX_FLOAT;
		for (int id = num_var; id < num_col; id++) {
			max_sol = std::max(solution[id], max_sol);
			min_sol = std::min(solution[id], min_sol);
		}

		//unpackSolution(data, rotationalInterlockingCheck, solution, num_var, _is_2D);

		double min_row_sol = MAX_FLOAT;
		double max_row_sol = MIN_FLOAT;
		for (int id = 0; id < num_row; id++) {
			min_row_sol = std::min(row_solution[id], min_row_sol);
			max_row_sol = std::max(row_solution[id], max_row_sol);
		}

		//// for debug
		//if (max_sol > 1e-5)
		//{
		//    cout << "Solution is" << endl;
		//    for (int id = 0; id < num_var; id++) {
		//        cout << solution[id] << " ";
		//    }
		//    cout << endl;
		//}
		if (_log_info)
		{
			std::cout << "Deadlock Test Info:\t min_row(BY-t):\t" << min_row_sol; //should be around zero
			std::cout << "\t max_row(BY-t):\t" << max_row_sol; //should be around zero
			std::cout << ",\t max_t:\t" << max_sol; //interlocking if max_t is around zero
			std::cout << ",\t min_t:\t" << min_sol;
			std::cout << ",\t average_t:\t" << -target_obj_value / num_row << std::endl;//interlocking if average_t is around zero
		}
		if (max_sol < _tolerance_t/*5e-6*/) {
			is_unique = true;
		}
		else {
			is_unique = false;
		}
	}
	else {
		// barrier solver not implemented
	}
	


	return is_unique;
}

int UniqueSolutionTest::LinearProgramValue(double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double& _value, 
	Eigen::VectorXd* _another_tested_velocity, bool _log_info, bool _ignore_row_greater, RenderElements* _render)
{
	// ==============================================================================================================
	// 1. compute the row value of the matrix
	// ==============================================================================================================
	ComputeRowValue(_log_info, _render);

	const int& n = matrix_.cols();
	//if (row_equal_.size() < n || row_less_.size() > 0 || row_greater_.size() < 1)
	//{
	//	return false;
	//}
	if (row_less_.size() > 0)
	{
		if (_log_info)
		{
			cout << "UniqueSolutionTest::LinearProgramValue: row_less_.size() > 0, row_less_.size() = " << row_less_.size() << ", matrix row num = " << matrix_.rows() << endl;
		}
		_value = 100.0;// a large value
		return -1;
	}
	else
	{
		if (_log_info)
		{
			cout << "GOOD UniqueSolutionTest::LinearProgramValue: row_less_.size() == 0, row_less_.size() = " << row_less_.size() << ", matrix row num = " << matrix_.rows() << endl;
		}
	}
	if (row_equal_.size() < n)
	{
		if (_log_info)
		{
			cout << "UniqueSolutionTest::LinearProgramValue: row_equal_.size() < n, row_equal_.size() = " << row_equal_.size() << ", n = " << n << ", matrix row num = " << matrix_.rows() << endl;
		}
		_value = 100.0;// a large value
		return 0;
	}
	else
	{
		if (_log_info)
		{
			cout << "GOOD UniqueSolutionTest::LinearProgramValue: row_equal_.size() >= n, row_equal_.size() = " << row_equal_.size() << ", n = " << n << ", matrix row num = " << matrix_.rows() << endl;
		}
	}

	if (_ignore_row_greater)
	{
		if (row_greater_.size() < 1)
		{
			if (_log_info)
			{
				cout << "UniqueSolutionTest::LinearProgramValue: row_greater_.size() < 1, row_greater_.size() = " << row_greater_.size() << ", matrix row num = " << matrix_.rows() << endl;
			}
			_value = 100.0;// a large value
			return 0;
		}
		else
		{
			if (_log_info)
			{
				cout << "GOOD UniqueSolutionTest::LinearProgramValue: row_greater_.size() >= 1, row_greater_.size() = " << row_greater_.size() << ", matrix row num = " << matrix_.rows() << endl;
			}
		}
	}
	// ==============================================================================================================
	// 2. compute an basis of the space orthogonal to the tested_velocity
	// we try to make the basis sparse vectors
	// solve Y^* X =0, the solution space is the orthogonal space (Y^* i.e. _tested_velocity)
	// ===============================================================================================================
	// find one value in _tested_velocity that is not 0
	int non_zero_index = -1;
	double non_zero_value = 0;
	for (int i = 0; i < matrix_.cols(); ++i)
	{
		if (abs((*tested_velocity_)[i]) > tolerance_)
		{
			non_zero_index = i;
			non_zero_value = (*tested_velocity_)[i];
			break;
		}
	}
	if (non_zero_index == -1)
	{
		cout << "!!!!!!!!!!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!!!!!!!!!!!!!!! UniqueSolutionTest::LinearProgramValue: tested_velocity computed as all zero" << endl;
		return 0;
	}
	// build a matrix of the basis, each column is a basis vector
	// matrix size is nx(n-1)
	vector<EigenTriple> basis_triplet;
	for (int iRow = 0; iRow < n; ++iRow)
	{
		// each basis satisfy Y^* X =0
		// we construct basis: 1 at the row iRow, and - tested_velocity[iRow] / non_zero_value at the row non_zero_index
		// when iRow == non_zero_index, it's not a basis we skip it
		int basis_index = -1;
		if (iRow < non_zero_index)
		{
			basis_index = iRow;
		}
		else if (iRow > non_zero_index)
		{
			basis_index = iRow - 1;
		}
		else
		{
			continue;
		}

		basis_triplet.push_back(EigenTriple(iRow, basis_index, 1));
		basis_triplet.push_back(EigenTriple(non_zero_index, basis_index, -(*tested_velocity_)[iRow] / non_zero_value));
	}
	EigenSpMat basis_matrix(n, n - 1);
	basis_matrix.setFromTriplets(basis_triplet.begin(), basis_triplet.end());

	//// check Y^* * basis_matrix = 0
	//Eigen::VectorXd check = basis_matrix.transpose() * (*tested_velocity_);// should be 0
	//double check_error = check.squaredNorm() / double(check.size());
	//if (check_error > 1e-6)
	//{
	//	cout << "!!!!!!!!!!!!!!!!!!!!!!!!!!!WARNING!!!!!!!!!!!!!!!!!!!!!!!!!!! UniqueSolutionTest::LinearProgramValue: tested_velocity_ * basis_matrix != 0, mean squared error = " << check_error << endl;
	//}
	//else
	//{
	//	cout << "GOOD UniqueSolutionTest::LinearProgramValue: tested_velocity_ * basis_matrix == 0, mean squared error = " << check_error << endl;
	//}

	// ============================================================================================================
	// 3. compute the coordinate of the row vector under the basis of the kernel space
	// ============================================================================================================
	int num_row_equal = row_equal_.size();
	EigenSpMat matrix_new_basis(num_row_equal, matrix_.cols() - 1);// size: num_row_equal x (n-1)
	vector<EigenTriple> matrix_new_basis_triplet;
	Eigen::Vector2i matrix_new_basis_size(matrix_new_basis.rows(), matrix_new_basis.cols());
	// solver matrix is matrix_new_basis * Gram matrix of the basis (Gram matrix = basis_matrix.transpose() * basis_matrix)
	EigenSpMat solver_matrix(num_row_equal, matrix_.cols() - 1);// size: num_row_equal x (n-1)
	vector<EigenTriple> solver_matrix_triplet;
	Eigen::Vector2i solver_matrix_size(solver_matrix.rows(), solver_matrix.cols());
	if (1) 
	{
		// because we constructed basis: 1 at the row iRow, and - tested_velocity[iRow] / non_zero_value at the row non_zero_index
		// so the coordinate of the row vector = row_vector with the non_zero_index element removed

		EigenSpMat row_equal_matrix(num_row_equal, matrix_.cols());
		vector<EigenTriple> row_equal_matrix_triplet;
		for (int i = 0; i < matrix_.outerSize(); ++i)
		{
			for (EigenSpMat::InnerIterator it(matrix_, i); it; ++it)
			{
				int row = it.row();
				int col = it.col();
				double value = it.value();
				// check whether this row is in row_equal_
				auto new_row = std::find(row_equal_.begin(), row_equal_.end(), row);

				if (new_row != row_equal_.end())
				{
					// find the new row index
					int new_row_index = std::distance(row_equal_.begin(), new_row);
					row_equal_matrix_triplet.push_back(EigenTriple(new_row_index, col, value));
				}
			}
		}
		row_equal_matrix.setFromTriplets(row_equal_matrix_triplet.begin(), row_equal_matrix_triplet.end());

		for (int i = 0; i < row_equal_matrix.outerSize(); ++i)
		{
			// outerSize = number of columns for column-major
			for (EigenSpMat::InnerIterator it(row_equal_matrix, i); it; ++it)
			{
				// inner iterator iterates over the non-zeros of the i-th column
				assert(it.col() == i);
				int row = it.row();
				int col = it.col();
				double value = it.value();
				int new_col = -1;
				if (col < non_zero_index)
				{
					new_col = col;
				}
				else if (col > non_zero_index)
				{
					new_col = col - 1;
				}
				else
				{
					break;// the value at non_zero_index is not needed in the new coordinate, go to next column
				}
				matrix_new_basis_triplet.push_back(EigenTriple(row, new_col, value));
			}
		}
		matrix_new_basis.setFromTriplets(matrix_new_basis_triplet.begin(), matrix_new_basis_triplet.end());


		// debug check equation: matrix_ = matrix_new_basis * basis_matrix.transpose()
		EigenSpMat matrix_check = matrix_new_basis * basis_matrix.transpose();
		double error = (row_equal_matrix - matrix_check).squaredNorm() / double(1.0/*row_equal_matrix.rows() * row_equal_matrix.cols()*/);//  this is the mean squared error
		if (error > 1e-6)
		{
			cout << "!!!!!!!!!!!!!!!!!!!!!!!!!!!WARNING!!!!!!!!!!!!!!!!!!!!!!!!!!! UniqueSolutionTest::IsUniqueSolution_LinearProgram: matrix_ != matrix_new_basis * basis_matrix.transpose(), mean squared error = " << error << endl;
		}

		solver_matrix = matrix_new_basis * basis_matrix.transpose() * basis_matrix;
		double prune_threshold = 1e-10; // Adjust based on your numerical tolerance
		solver_matrix.prune(prune_threshold);
		// convert the solver_matrix to triplet form
		int count_non_zero = 0;
		for (int i = 0; i < solver_matrix.outerSize(); ++i)
		{
			for (EigenSpMat::InnerIterator it(solver_matrix, i); it; ++it)
			{
				solver_matrix_triplet.push_back(EigenTriple(it.row(), it.col(), it.value()));
				count_non_zero++;
			}
		}
		if (_log_info)
			cout << "solver_matrix has " << count_non_zero << " non-zero values" << "ratio = " << double(count_non_zero) / double(solver_matrix.rows() * solver_matrix.cols()) << endl;

		if (_another_tested_velocity != nullptr)// for debug purpose
		{

			Eigen::VectorXd check_less = row_equal_matrix * (*_another_tested_velocity);

			// there should be at least one negative value in check_less
			bool has_negative = false;
			for (int i = 0; i < check_less.size(); ++i)
			{
				if (check_less[i] < -tolerance_)
				{
					has_negative = true;
					cout << "GGGGGGGGGGGGGGGGGGGGGGOOD UniqueSolutionTest::LinearProgramValue: _another_tested_velocity has some value < 0" << endl;
					cout << "check_less = " << check_less.transpose() << endl;
					break;
				}
			}
			if (has_negative == false)
			{
				cout << "!!!!!!!!!!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!!!!!!!!!!!!!!! UniqueSolutionTest::LinearProgramValue: _another_tested_velocity DOES NOT have value < 0" << endl;
				cout << "check_less = " << check_less.transpose() << endl;

			}
			
			Eigen::VectorXd check_zero = row_equal_matrix * (*tested_velocity_);
			double max_abs = 0;
			for (int i = 0; i < check_zero.size(); ++i)
			{
				max_abs = std::max(fabs(check_zero[i]), max_abs);
			}
			if (max_abs > tolerance_)
			{
				cout << "!!!!!!!!!!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!!!!!!!!!!!!!!! UniqueSolutionTest::LinearProgramValue: row_equal_matrix * (*tested_velocity_) have value != 0" << endl;
				cout << "max_abs = " << max_abs << endl;
				cout << "check_zero = " << check_zero.transpose() << endl;
			}
			else
			{
				cout << "GGGGGGGGGGGGGGGGGGGOOD UniqueSolutionTest::LinearProgramValue: row_equal_matrix * (*tested_velocity_) has all value == 0" << endl;
			}

			// find the coordinate of _another_tested_velocity under the (tested_velocity_, basis) basis in this bigger space
			// we construct a matrix whose column is (tested_velocity_, basis)
			// then solve the linear equation to find the coordinate
			vector<EigenTriple> full_basis_triplet;
			for (int iRow = 0; iRow < n; ++iRow)
			{
				// tested_velocity_ column
				full_basis_triplet.push_back(EigenTriple(iRow, 0, (*tested_velocity_)[iRow]));
			}
			for (int iRow = 0; iRow < n; ++iRow)
			{
				// each basis satisfy Y^* X =0
				// we construct basis: 1 at the row iRow, and - tested_velocity[iRow] / non_zero_value at the row non_zero_index
				// when iRow == non_zero_index, it's not a basis we skip it
				int basis_index = -1;
				if (iRow < non_zero_index)
				{
					basis_index = iRow + 1;
				}
				else if (iRow > non_zero_index)
				{
					basis_index = iRow;
				}
				else
				{
					continue;
				}
				full_basis_triplet.push_back(EigenTriple(iRow, basis_index, 1));
				full_basis_triplet.push_back(EigenTriple(non_zero_index, basis_index, -(*tested_velocity_)[iRow] / non_zero_value));
			}
			EigenSpMat full_basis_matrix(n, n);
			full_basis_matrix.setFromTriplets(full_basis_triplet.begin(), full_basis_triplet.end());
			Eigen::SparseLU<Eigen::SparseMatrix<double> > full_basis_solver;
			full_basis_solver.analyzePattern(full_basis_matrix);
			full_basis_solver.factorize(full_basis_matrix);
			Eigen::VectorXd coordinate = full_basis_solver.solve(*_another_tested_velocity);

			cout << "first coordinate (should NOT be 0): " << coordinate[0] << endl;

			// check solver_matrix * coordinate_basis = row_equal_matrix * (_another_tested_velocity)
			Eigen::VectorXd coordinate_basis = coordinate.tail(n - 1);
			Eigen::VectorXd check_less2 = solver_matrix * coordinate_basis;
			double error2 = (check_less2 - check_less).squaredNorm() / double(1.0/*check_less.size()*/);//  this is the mean squared error
			if (error2 > 1e-6)
			{
				cout << "!!!!!!!!!!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!!!!!!!!!!!!!!! UniqueSolutionTest::LinearProgramValue: solver_matrix * coordinate_basis != row_equal_matrix * (_another_tested_velocity), mean squared error = " << error2 << endl;
			}
			else
			{
				cout << "GGGGGGGGGGGGGGGGGGGOOD UniqueSolutionTest::LinearProgramValue: solver_matrix * coordinate_basis == row_equal_matrix * (_another_tested_velocity), mean squared error = " << error2 << endl;
			}

			// check check_less2 has some value < 0
			has_negative = false;
			for (int i = 0; i < check_less2.size(); ++i)
			{
				if (check_less2[i] < -tolerance_)
				{
					has_negative = true;
					cout << "GGGGGGGGGGGGGGGGGGGOOD UniqueSolutionTest::LinearProgramValue: coordinate_basis has some value < 0" << endl;
					cout << "check_less2 = " << check_less2.transpose() << endl;
					break;
				}
			}
			if (has_negative == false)
			{
				cout << "!!!!!!!!!!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!!!!!!!!!!!!!!! UniqueSolutionTest::LinearProgramValue: coordinate_basis DOES NOT have value < 0" << endl;
				cout << "check_less2 = " << check_less2.transpose() << endl;
			}

		}
	}
	else // previous method,  I think this is wrong
	{
		matrix_new_basis = matrix_ * basis_matrix;
		// TODO consider pruned() the numerical small value to zero
		// convert the matrix_new_basis to triplet form
		for (int i = 0; i < matrix_new_basis.outerSize(); ++i)
		{
			for (EigenSpMat::InnerIterator it(matrix_new_basis, i); it; ++it)
			{
				matrix_new_basis_triplet.push_back(EigenTriple(it.row(), it.col(), it.value()));
			}
		}
		//Eigen::Vector2i matrix_new_basis_size(matrix_new_basis.rows(), matrix_new_basis.cols());
	}


	// ============================================================================================================
	// 4. check deadlock
	//  method 1: too slow, and memorary not enough, 0 in interior(Conv(row_equal_coordinates))
	//  method 2: Same as InterlockingSolver_Clp<Scalar>::isRotationalInterlocking
	// ====================================================================================================
	bool is_unique = false;
	// notice that the matrix B to be tested is not the one that should be tested in deadlock test
	// the converted row_equal_coordinates form the matrix to be in the deadlock test
	//

	// deadlock test same as InterlockingSolver_Clp<Scalar>::isRotationalInterlocking
	// 
	// checkSpecialCase
	//std::cout << "special case check" << std::endl;
	bool check_special_case = false;
	Eigen::SparseQR<Eigen::SparseMatrix<double>,
		Eigen::COLAMDOrdering<int> > solver;
	solver.setPivotThreshold(_rank_tolerance);
	solver.compute(solver_matrix.transpose());
	if (solver_matrix.cols() - solver.rank() == 0) {
		//cout << "interlocking matrix rank is full" << endl;
		check_special_case = true;
	}
	else {
		Eigen::VectorXd solution = Eigen::MatrixXd(solver.matrixQ()).rightCols(solver_matrix.cols() - solver.rank()).col(0);
		//cout << "interlocking matrix rank is not full, so non-zero solution surely exists, no need LP solve" << endl;
		//std::cout << "||A * x||: " << (solver_matrix * solution).norm() << ", ||x||: " << solution.norm() << std::endl;
		//unpackSolution(data, rotationalInterlockingCheck, solution.data(), copy_size[1], _is_2D);
		check_special_case = false;
	}
	if (check_special_case == false) {
		//cout << "NOTEEEE solution is not unique because interlocking matrix rank is not full" << endl;
		is_unique = false;
		_value = 100.0;// a large value
		return 0;
	}

	// appendAuxiliaryVariables
	vector<EigenTriple> appended_matrix_triplet = solver_matrix_triplet;
	Eigen::Vector2i appended_matrix_size = solver_matrix_size;
	int num_var = solver_matrix_size[1];
	int& num_row = appended_matrix_size[0];
	int& num_col = appended_matrix_size[1];
	for (size_t id = 0; id < num_row; id++) {
		appended_matrix_triplet.push_back(EigenTriple(id, num_col + id, -1));
	}
	appended_matrix_size[1] += num_row;

	//std::cout << "solve" << std::endl;
	//solve(data, appended_matrix_triplet, true, appended_matrix_size[0], appended_matrix_size[1], num_var, true);*/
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
	spatMat.setFromTriplets(appended_matrix_triplet.begin(), appended_matrix_triplet.end());

	//cout << "spatMat " << spatMat.rows() << " " << spatMat.cols() << " " << spatMat.nonZeros() << endl;
	//cout << spatMat << endl;

	CoinPackedMatrix matrix(true, num_row, num_col, spatMat.nonZeros(), spatMat.valuePtr(), spatMat.innerIndexPtr(),
		spatMat.outerIndexPtr(), spatMat.innerNonZeroPtr());

	// boundaries for rows and colums values

	double* objective = new double[num_col];
	double* rowLower = new double[num_row];
	double* rowUpper = new double[num_row];
	double* colLower = new double[num_col];
	double* colUpper = new double[num_col];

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
		rowUpper[id] = 0;// COIN_DBL_MAX;//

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
			colUpper[id] = 1;//1;//
	}

	bool simplex_solver = true;
	if (simplex_solver) {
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
		model.setPrimalTolerance(_lp_tolerance);//For a feasible solution no primal infeasibility, i.e., constraint violation, may exceed this value
		model.setMaximumSeconds(5.0);
		// Solve
		//cout << "UniqueSolutionTest::LinearProgramValue: start solving LP problem with ClpSimplex solver..." << endl;
		model.primal();
		//cout << "UniqueSolutionTest::LinearProgramValue: finish solving LP problem." << endl;

		/* Status of problem:
		0 - optimal
		1 - primal infeasible
		2 - dual infeasible
		3 - stopped on iterations etc
		4 - stopped due to errors
		*/
		// Non-optimal solver status is handled by the returned LP value/id; avoid noisy terminal output during decompose.

		// Solution
		const double target_obj_value = model.rawObjectiveValue();
		double* solution = model.primalColumnSolution();
		double* row_solution = model.primalRowSolution();

		double max_sol = 0;
		double min_sol = MAX_FLOAT;
		for (int id = num_var; id < num_col; id++) {
			max_sol = std::max(solution[id], max_sol);
			min_sol = std::min(solution[id], min_sol);
		}

		//unpackSolution(data, rotationalInterlockingCheck, solution, num_var, _is_2D);

		double min_row_sol = MAX_FLOAT;
		double max_row_sol = MIN_FLOAT;
		for (int id = 0; id < num_row; id++) {
			min_row_sol = std::min(row_solution[id], min_row_sol);
			max_row_sol = std::max(row_solution[id], max_row_sol);
		}

		//// for debug
		//if (max_sol > 1e-5)
		//{
		//    cout << "Solution is" << endl;
		//    for (int id = 0; id < num_var; id++) {
		//        cout << solution[id] << " ";
		//    }
		//    cout << endl;
		//}

		//std::cout << "Deadlock Test Info:\t min_row(BY-t):\t" << min_row_sol; //should be around zero
		//std::cout << "\t max_row(BY-t):\t" << max_row_sol; //should be around zero
		//std::cout << ",\t max_t:\t" << max_sol; //interlocking if max_t is around zero
		//std::cout << ",\t min_t:\t" << min_sol;
		//std::cout << ",\t average_t:\t" << -target_obj_value / num_row << std::endl;//interlocking if average_t is around zero

		//_value = max_sol;
		_value = -target_obj_value;
		if (max_sol < _tolerance_t/*5e-6*/) {
			is_unique = true;
		}
		else {
			is_unique = false;
		}
	}
	else {
		// barrier solver
		ClpInterior int_model;
		ClpCholeskyDense* cholesky = new ClpCholeskyDense();

		CoinMessageHandler handler;
		handler.setLogLevel(0); //set loglevel to zero will silence the solver
		int_model.passInMessageHandler(&handler);
		int_model.newLanguage(CoinMessages::us_en);

		int_model.loadProblem(matrix, colLower, colUpper, objective, rowLower, rowUpper);
		int_model.setCholesky(cholesky);

		int_model.setPrimalTolerance(_lp_tolerance);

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
		// Non-optimal solver status is handled by the returned LP value/id; avoid noisy terminal output during decompose.

		// Solution
		const double target_obj_value = int_model.rawObjectiveValue();
		double* solution = int_model.primalColumnSolution();
		double max_sol = 0;
		for (int id = num_var; id < num_col; id++) {
			max_sol = std::max(solution[id], max_sol);
		}

		//unpackSolution(data, rotationalInterlockingCheck, solution, num_var, _is_2D);

		//verify solution

		double* row_solution = int_model.primalRowSolution();

		double min_row_sol = MAX_FLOAT;
		for (int id = 0; id < num_row; id++) {
			min_row_sol = std::min(row_solution[id], min_row_sol);
		}

		//std::cout << "min_row:\t" << min_row_sol; //should be around zero
		//std::cout << ",\tmax_t:\t" << std::abs(max_sol); //interlocking if max_t is around zero
		//std::cout << ",\taverage_t:\t" << std::abs(target_obj_value) / num_row << std::endl;//interlocking if average_t is around zero
		//_value = max_sol;
		_value = -target_obj_value;
		if (max_sol < _tolerance_t/*5e-6*/) {
			is_unique = true;
		}
		else {
			is_unique = false;
		}
	}

	int output = 0;
	if (is_unique == true)
	{
		output = 1;
	}
	else
	{
		output = 0;
	}

	return output;

}

void UniqueSolutionTest::SetMatrix(const vector<EigenTriple>& _matrix_triplet, const Eigen::Vector2i& _matrix_size)
{
	matrix_.resize(_matrix_size.x(), _matrix_size.y());
	matrix_.data().squeeze();
	matrix_.setFromTriplets(_matrix_triplet.begin(), _matrix_triplet.end());
}

void UniqueSolutionTest::ComputeRowValue(bool _log_info, RenderElements* _render)
{
	assert(matrix_.cols() == tested_velocity_->rows());
	if (matrix_.cols() != tested_velocity_->rows())
	{
		cout << "!!!!!!!!!!!!!!!!!!!!!!!!!!!ERROR!!!!!!!!!!!!!!!!!!!!!!!!!!! UniqueSolutionTest::ComputeRowValue: matrix_.cols() != tested_velocity_->rows()" << endl;
		cout << "matrix_.cols() = " << matrix_.cols() << ", tested_velocity_->rows() = " << tested_velocity_->rows() << endl;
	}
	Eigen::VectorXd row_values = matrix_* (*tested_velocity_);

	// print row values
	//cout << "Row values: " << row_values.transpose() << endl;

	// for debug
	bool render_row_less = true;
	row_less_vertices_.clear();

	row_equal_.clear();
	row_greater_.clear();
	row_less_.clear();
	for (int i = 0; i < row_values.rows(); ++i)
	{
		if (row_values[i] > tolerance_)
		{
			row_greater_.push_back(i);
		}
		else if (row_values[i] < -tolerance_)
		{
			row_less_.push_back(i);
			if (_log_info)
			{
				cout << "row_less_ DETECTED!!!!!!!!!! UniqueSolutionTest::ComputeRowValue: row_values[" << i << "] < -tolerance_, row_values[" << i << "] = " << row_values[i] << endl;
				//cout << "tested_velocity_: " << (*tested_velocity_).transpose() << endl;
				//cout << "matrix row " << i << ": ";
				//for (int iCol = 0; iCol < matrix_.cols(); ++iCol)
				//{
				//	double value = matrix_.coeff(i, iCol);
				//	cout << value << " ";
				//}
				//cout << endl;

				if (render_row_less)
				{
					// find the vertex position cooresponds to this row
					int rowID = 0;
					for (shared_ptr<ContactGraphEdge<double>> edge : graph_->edges)
					{
						shared_ptr<ContactGraphNode<double>> nodeA = graph_->nodes[edge->partIDA];
						shared_ptr<ContactGraphNode<double>> nodeB = graph_->nodes[edge->partIDB];

						for (size_t id = 0; id < edge->size(); id++)
						{
							shared_ptr<_Polygon<double>> poly = edge->polygons[id];
							for (auto ver : poly->vers)
							{
								Eigen::Vector3d pt = (ver->pos).template cast<double>();

								if (rowID == i)
								{
									cout << "FIND IT, row_less_ vertex position: " << pt.transpose() << endl;
									row_less_vertices_.push_back(pt);
									//cout << "row_less_ vertex: " << pt.transpose() << endl;

									if (_render != nullptr)
									{
										_render->AddPoint(pt, Eigen::Vector3d(0, 1, 0));
										cout << "Add point at " << pt.transpose() << endl;
									}

								}

								rowID++;
							}
						}
					}
				}
			}
		}
		else
		{
			row_equal_.push_back(i);
		}
	}


}
