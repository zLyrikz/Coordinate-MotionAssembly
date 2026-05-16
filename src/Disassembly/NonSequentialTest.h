#pragma once
#include "VelocityData.h"
#include "ContactGraph.h"
#include "InterlockingSolver.h"
#include "Mesh/PolyMesh.h"
#include "Modeling/PartGraph.h"
// base class that cover 2D and 3D assembly versions
class NonSequentialTest
{
public:
	typedef shared_ptr<ContactGraph<double>> pContactGraph;

	enum class AssemblyType {Deadlock, NonSequential, Other};

public:
	// initialize real parts geometry: polymesh
	// or initialize with abstract parts: contact normals (consider translation only)
	NonSequentialTest(const std::vector<shared_ptr<PolyMesh<double>>>& _parts, double _lp_tolerance = 1e-5, double _tolerance_t = 1e-4, double _rank_tolerance = 1e-5, double _tolerance_velocity = 1e-5);
	NonSequentialTest(const PartGraph* _part_graph, const vector<vector<Vector3d>>* _contacts_normals, double _lp_tolerance = 1e-5, double _tolerance_t = 1e-4, double _rank_tolerance = 1e-5, double _tolerance_velocity = 1e-5);
	virtual ~NonSequentialTest();

	void SetAsTranslationalOnlyTest();

	// About tolerance
	// 1. linear program solver lp_tolerance; 2. regard t as 0 when t < some tolerance_t; 3. rank computation pivot rank_tolerance
	void SetTolerance(double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_velocity);
	void SetFixedPart(unsigned _fixed_part_id);

	AssemblyType Test();
	// solution velocity includes the fixed part
	void GetSolution(VelocityData& _solution) const;
	void GetInitialTestSolution(VelocityData& _velocity) const;

	// for debug
	virtual bool IsSolution(const Eigen::MatrixXd& _tested_velocity) const;// only translation component(input matrix size part_num*3)

protected:
	// return NonSequential if it is possibly non-sequential, need further check
	// also output the velocity solution
	AssemblyType InitialTest(VelocityData& _velocity) const;
	AssemblyType FurtherTest(VelocityData& _velocity) const;

	// assume 
	// 1. not deadlock
	// 2. part local frame are the same
	// 
	// non-sequential iff any two part velocities are different;
	AssemblyType CheckAssemblyType(VelocityData& _velocity) const;

	// return true iff assembly is deadlock
	bool DeadlockTest(const std::vector<unsigned>& _fixed_parts_id, VelocityData* _velocity = nullptr) const;// select DeaLock test function based on input type
	virtual bool DeadlockTest(const std::vector<shared_ptr<PolyMesh<double>>>& _parts, const std::vector<unsigned>& _fixed_parts_id, VelocityData* _velocity = nullptr) const;
	virtual bool DeadlockTest(const PartGraph* _part_graph, const vector<vector<Vector3d>>* _contacts_normals, const std::vector<unsigned>& _fixed_parts_id, VelocityData* _velocity = nullptr) const;

protected:
	//pContactGraph graph_;

	// different input data representation
	enum InputType {RealParts, AbstractParts_NormalOnly};
	InputType input_type_;

	// real parts geometry
	const std::vector<shared_ptr<PolyMesh<double>>>& parts_;

	// abstract parts: contact normals
	const vector<vector<Vector3d>>* contacts_normals_;
	const PartGraph* part_graph_;

	int part_num_;
	unsigned fixed_part_id_;

	double lp_tolerance_;
	double tolerance_t_;
	double rank_tolerance_;
	double tolerance_velocity_norm_;

	bool is_translational_only_test_;

	//result
	VelocityData initial_test_velocity_;
	VelocityData furthur_test_velocity_;
	bool is_futhur_velocity_computed_;
};

