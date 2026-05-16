#include "NonSequentialTest.h"
#include "InterlockingSolver_Clp.h"
//#include "ClpSimplex.hpp"
#include <iostream>
using std::cout;
using std::endl;
NonSequentialTest::NonSequentialTest(const std::vector<shared_ptr<PolyMesh<double>>>& _parts, double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_velocity)
	:parts_(_parts)
{
	input_type_ = InputType::RealParts;
	contacts_normals_ = nullptr;
	part_graph_ = nullptr;
	part_num_ = parts_.size();
	SetTolerance(_lp_tolerance, _tolerance_t, _rank_tolerance, _tolerance_velocity);
	SetFixedPart(parts_.size() - 1);// fix last one by default
	is_futhur_velocity_computed_ = false;
	is_translational_only_test_ = false;
}

NonSequentialTest::NonSequentialTest(const PartGraph* _part_graph, const vector<vector<Vector3d>>* _contacts_normals, double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_velocity)
	:parts_(vector<shared_ptr<PolyMesh<double>>>{shared_ptr<PolyMesh<double>>(nullptr)})
{
	input_type_ = InputType::AbstractParts_NormalOnly;

	contacts_normals_ = _contacts_normals;
	part_graph_ = _part_graph;
	part_num_ = part_graph_->GetPartNum();
	SetTolerance(_lp_tolerance, _tolerance_t, _rank_tolerance, _tolerance_velocity);
	SetFixedPart(part_num_ - 1);// fix last one by default
	is_futhur_velocity_computed_ = false;
	is_translational_only_test_ = false;

}

NonSequentialTest::~NonSequentialTest()
{
}

void NonSequentialTest::SetAsTranslationalOnlyTest()
{
	is_translational_only_test_ = true;
}

void NonSequentialTest::SetTolerance(double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_velocity)
{
	lp_tolerance_ = _lp_tolerance;
	tolerance_t_ = _tolerance_t;
	rank_tolerance_ = _rank_tolerance;
	tolerance_velocity_norm_ = _tolerance_velocity;
}

void NonSequentialTest::SetFixedPart(unsigned _fixed_part_id)
{
	fixed_part_id_ = _fixed_part_id;
}

NonSequentialTest::AssemblyType NonSequentialTest::Test()
{
	cout << "Non Sequential Test start, mode = ";
	if (is_translational_only_test_)
	{
		cout << "Translational Only Test" << endl;
	}
	else
	{
		cout << "Rotational Test" << endl;
	}

	// an initial test to check if it's deadlock and other types
	// if the solution velocity is non-seuqntial, then need further check if all solutions are non-sequntial
	// fix one part to test
	AssemblyType initial_test_type = InitialTest(initial_test_velocity_);
	
	AssemblyType final_type = initial_test_type;
	if (initial_test_type == AssemblyType::NonSequential)
	{
		VelocityData further_velocity;
		final_type = FurtherTest(further_velocity);// fix each pair of parts to test
		// check what disassembly velocity do you find in this further test
		if (final_type == AssemblyType::Other)
		{
			is_futhur_velocity_computed_ = true;
			furthur_test_velocity_ = further_velocity;
		}
	}

	return final_type;
}

void NonSequentialTest::GetSolution(VelocityData& _solution) const
{
	if (is_futhur_velocity_computed_)
	{
		_solution = furthur_test_velocity_;
	}
	else
	{
		_solution = initial_test_velocity_;
	}
}

void NonSequentialTest::GetInitialTestSolution(VelocityData& _velocity) const
{
	_velocity = initial_test_velocity_;
}

bool NonSequentialTest::IsSolution(const Eigen::MatrixXd& _tested_velocity) const
{
	if (_tested_velocity.rows() != part_num_ || _tested_velocity.cols() != 3)
	{
		cout << "NonSequentialTest::IsSolution: input matrix size error" << endl;
		return false;
	}

	bool is_solution_ = false;
	if (input_type_ == InputType::AbstractParts_NormalOnly)
	{
		// build matrix B 
		shared_ptr<ContactGraph<double>> graph = make_shared<ContactGraph<double>>();
		vector<bool> atboundary(part_graph_->GetPartNum(), false);// set no fixed part to build full contact matrix
		graph->buildNormalOnlyAbstractGraph(*part_graph_, atboundary, *contacts_normals_);

		bool is_centroid_origin = true;
		InterlockingSolver<double> build_matrix(graph, is_centroid_origin);
		vector<Eigen::Triplet<double>> triplet;
		Eigen::Vector2i matrix_size;
		build_matrix.computeTranslationalInterlockingMatrix(triplet, matrix_size);
		Eigen::SparseMatrix<double> B(matrix_size(0), matrix_size(1));
		B.setFromTriplets(triplet.begin(), triplet.end());

		// construct velocity Y
		Eigen::VectorXd tested_velocity = Eigen::VectorXd::Zero(3 * part_num_);
		for (int iPart = 0; iPart < part_num_; ++iPart)
		{
			tested_velocity.segment<3>(3 * iPart) = _tested_velocity.row(iPart).transpose();
		}

		// check if Y is a solution: BY>=0
		if (B.cols() != tested_velocity.size())
		{
			cout << "NonSequentialTest::IsSolution: matrix size error B.cols() != tested_velocity.size()" << endl;
			assert(false);
			return false;
		}
		Eigen::VectorXd BY = B * tested_velocity;
		if (BY.minCoeff() >= -1e-5)
		{
			is_solution_ = true;
		}
	}
	else if (input_type_ == InputType::RealParts)
	{
		// build matrix B 
		shared_ptr<ContactGraph<double>> graph = make_shared<ContactGraph<double>>();
		vector<bool> atboundary(part_num_, false);
		double tolerance_mesh = 1e-3;
		graph->buildFromMeshes(parts_, atboundary, tolerance_mesh);

		bool is_centroid_origin = true;
		InterlockingSolver<double> build_matrix(graph, is_centroid_origin);
		vector<Eigen::Triplet<double>> triplet;
		Eigen::Vector2i matrix_size;
		build_matrix.computeRotationalInterlockingMatrix(triplet, matrix_size);
		Eigen::SparseMatrix<double> B(matrix_size(0), matrix_size(1));
		B.setFromTriplets(triplet.begin(), triplet.end());

		// construct velocity Y set angular component=0
		Eigen::VectorXd tested_velocity = Eigen::VectorXd::Zero(6 * part_num_);
		for (int iPart = 0; iPart < part_num_; ++iPart)
		{
			tested_velocity.segment<3>(6 * iPart) = _tested_velocity.row(iPart).transpose();
		}

		// check if Y is a solution: BY>=0
		if (B.cols() != tested_velocity.size())
		{
			cout << "NonSequentialTest::IsSolution: matrix size error B.cols() != tested_velocity.size()" << endl;
			assert(false);
			return false;
		}
		Eigen::VectorXd BY = B * tested_velocity;
		if (BY.minCoeff() >= -1e-5)
		{
			is_solution_ = true;
		}
	}
	else
	{
		cout << "NonSequentialTest::IsSolution: input type error" << endl;
		assert(false);
		return false;
	}

	return is_solution_;
}

NonSequentialTest::AssemblyType NonSequentialTest::InitialTest(VelocityData& _velocity) const
{
	// a 3D implementation

	// fix one part
	std::vector<unsigned> fix_last_part{ fixed_part_id_ };

	bool is_deadlock = DeadlockTest(fix_last_part, &_velocity);
	
	//bool is_deadlock = DeadlockTest(parts_, fix_last_part, &_velocity);

	if (is_deadlock)
	{
		//cout << "InitialTest : Deadlock" << endl;
		return AssemblyType::Deadlock;
	}

	AssemblyType type = CheckAssemblyType(_velocity);
	if (type == AssemblyType::NonSequential)
	{
		//cout << "InitialTest : NonSequential " << endl;
	}
	else
	{
		//cout << "InitialTest : Other " << endl;
	}
	return type;
}

NonSequentialTest::AssemblyType NonSequentialTest::FurtherTest(VelocityData& _velocity) const
{
	//int num_part = parts_.size();

	// perform deadlock test, for all part combiniations (i,j), setting velocity Yi=Yj=0
	// if exist non-deadlock case, return type: other assembly
	for (unsigned i = 0; i < part_num_; ++i)
	{
		for (unsigned j = i + 1; j < part_num_; ++j)
		{
			std::vector<unsigned> fix_last_part{ i , j  };
			VelocityData velocity;
			//bool is_deadlock = DeadlockTest(parts_, fix_last_part, &velocity);
			bool is_deadlock = DeadlockTest(fix_last_part, &velocity);

			if (!is_deadlock)
			{
				_velocity = velocity;
				return AssemblyType::Other;
			}
		}
	}

	return AssemblyType::NonSequential;
}

NonSequentialTest::AssemblyType NonSequentialTest::CheckAssemblyType(VelocityData& _velocity) const
{
	int num_part = _velocity.traslation.size();
	assert(num_part == part_num_);

	// compare velocity for all part combiniations (i,j)
	// if exist two part velocity are the same, return type: other assembly
	if (!is_translational_only_test_)
	{

		for (int i = 0; i < num_part; ++i)
		{
			for (int j = i + 1; j < num_part; ++j)
			{
				if ((_velocity.traslation[i] - _velocity.traslation[j]).norm() < tolerance_velocity_norm_)
				{
					if ((_velocity.rotation[i] - _velocity.rotation[j]).norm() < tolerance_velocity_norm_)
					{
						return AssemblyType::Other;
					}
				}
			}
		}
	}
	else
	{
		for (int i = 0; i < num_part; ++i)
		{
			for (int j = i + 1; j < num_part; ++j)
			{
				if ((_velocity.traslation[i] - _velocity.traslation[j]).norm() < tolerance_velocity_norm_)
				{
					return AssemblyType::Other;
				}
			}
		}
	}

	return AssemblyType::NonSequential;
}

bool NonSequentialTest::DeadlockTest(const std::vector<unsigned>& _fixed_parts_id, VelocityData* _velocity) const
{
	bool is_deadlock = false;
	if (input_type_ == InputType::AbstractParts_NormalOnly)
	{
		is_deadlock = DeadlockTest(part_graph_, contacts_normals_, _fixed_parts_id, _velocity);
	}
	else if (input_type_ == InputType::RealParts)
	{
		is_deadlock = DeadlockTest(parts_, _fixed_parts_id, _velocity);
	}
	else
	{
		cout << "NonSequentialTest::DeadlockTest(): input type error" << endl;
		assert(false);
	}
	return is_deadlock;
}

bool NonSequentialTest::DeadlockTest(const std::vector<shared_ptr<PolyMesh<double>>>& _parts, const std::vector<unsigned>& _fixed_parts_id, VelocityData* _velocity) const
{
	// 3D assembly version
	
	// TODO avoid building graph many times: build a graph without boundary, then assign boundary parts accordingly
	// and avoid building interlocking matrix too many times!!!!

	shared_ptr<ContactGraph<double>> graph = make_shared<ContactGraph<double>>();
	vector<bool> atboundary(_parts.size(), false);
	for (const unsigned& iFix : _fixed_parts_id)
	{
		atboundary[iFix] = true;
	}
	double tolerance_mesh = 1e-3;
	graph->buildFromMeshes(_parts, atboundary, tolerance_mesh);

	// deadlock test
	bool is_centroid_origin = true;
	InterlockingSolver_Clp<double> check_deadlock(graph, SIMPLEX, is_centroid_origin);
	check_deadlock.SetTolerance(lp_tolerance_, tolerance_t_, rank_tolerance_);
	shared_ptr<typename InterlockingSolver<double>::InterlockingData> velocity;
	bool is_deadlock;
	if (is_translational_only_test_)
	{
		is_deadlock = check_deadlock.isTranslationalInterlocking(velocity);
	}
	else
	{
		is_deadlock = check_deadlock.isRotationalInterlocking(velocity);
	}

	// This InterlockingData class is exactly the same as VelocityData class, we just implement it twice with different class name
	if (_velocity != nullptr)
	{
		_velocity->center = velocity->center;
		_velocity->traslation = velocity->traslation;
		_velocity->rotation = velocity->rotation;
	}

	return is_deadlock;
}

bool NonSequentialTest::DeadlockTest(const PartGraph* _part_graph, const vector<vector<Vector3d>>* _contacts_normals, const std::vector<unsigned>& _fixed_parts_id, VelocityData* _velocity) const
{
	shared_ptr<ContactGraph<double>> graph = make_shared<ContactGraph<double>>();
	vector<bool> atboundary(_part_graph->GetPartNum(), false);
	for (const unsigned& iFix : _fixed_parts_id)
	{
		atboundary[iFix] = true;
	}
	graph->buildNormalOnlyAbstractGraph(*_part_graph, atboundary, *_contacts_normals);

	// deadlock test
	bool is_centroid_origin = true;
	InterlockingSolver_Clp<double> check_deadlock(graph, SIMPLEX, is_centroid_origin);
	check_deadlock.SetTolerance(lp_tolerance_, tolerance_t_, rank_tolerance_);
	shared_ptr<typename InterlockingSolver<double>::InterlockingData> velocity;
	bool is_deadlock = check_deadlock.isTranslationalInterlocking(velocity);

	// This InterlockingData class is exactly the same as VelocityData class, we just implement it twice with different class name
	if (_velocity != nullptr)
	{
		_velocity->center = velocity->center;
		_velocity->traslation = velocity->traslation;
		_velocity->rotation = velocity->rotation;
	}

	return is_deadlock;
}
