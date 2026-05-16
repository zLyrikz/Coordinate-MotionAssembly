#pragma once
//#include "PenroseContact.h"
#include "Modeling/PartGraph.h"
#include "Modeling/ShellAssembly.h"
#include "Render/RenderElements.h"
#include <Eigen/Core>
#include <Discregrid/All>

using std::vector;

// NOTICE, keep the input base mesh normal orientation correct (so left side of halfedge is the part)

// used for providing 1. parameters and 2. objective function for coordinate deform optimization
// 1. data convert between: raw parameter vector and assembly model data
// 2. objective function and constraints for optimization
class CoordinateDeformInfo
{
public:
	CoordinateDeformInfo(const ShellAssembly* _initial_assembly, const PartGraph& _part_graph,
		int _distance_smooth_shape_id, const Discregrid::CubicLagrangeDiscreteGrid* _distance_smooth_shape,
		int _sdf_coarse_shape_id, const Discregrid::CubicLagrangeDiscreteGrid* _sdf_coarse_shape,
		const vector<Eigen::Vector3d>& _penrose_normal, const vector<Eigen::Vector3d>& _key_relative_velocity, const vector<Eigen::Vector3d>& _penrose_tangent,
		const vector<int>& _constraint1_greater_index, 
		const vector<array<int, 2>>& key_contact_pairs, const vector<vector<OpenMesh::EdgeHandle>>& key_edges);
	~CoordinateDeformInfo();

	void PrepareInfoForRotationSearch(double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_equal);
	const Eigen::VectorXd* GetTargetPackedVelocity() const { return &target_packed_velocity_; }
	double GetToleranceT() const { return tolerance_t_; }
	double GetLpTolerance() const { return lp_tolerance_; }
	double GetRankTolerance() const { return rank_tolerance_; }
	double GetToleranceEqual() const { return tolerance_equal_; }

	// for debug
	void OffsetVertex(vector<vector<OpenMesh::Vec3f>>& _offset_vertex, double _offset_distance) const;

	// assembly model parameter: base surface vertex coordinate(3D), edge offset directions(3D)
	void UpdateAssemblyModel(const Eigen::VectorXd& _x);
	void SetAssemblyModelToInitial();
	void GetAssemblyModel(BaseSurface& _base_surface, ShellAssembly& _assembly) const;
	ShellAssembly* GetAssemblyModel_ToModify() { return &assembly_; }
	const ShellAssembly* GetInitialAssemblyModel() const { return initial_assembly_; }
	vector<Eigen::Vector3d>* GetPenroseNormal() { return &penrose_normal_; }// not const, allow modification of it

	// ------------------------------------------------------
	// function value and gradient
	// ------------------------------------------------------

	// --------------------- constraints ---------------------

	//// for each key contact pair, two key contact edges
	//// each key contact edge:
	//// f = -(n_key * n_penrose); n_penrose is the allowed normal direction of penrose contact
	//// we want f <= 0
	//void KeyContactDirection(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const;
	//int GetKeyContactDirectionNum() const
	//{
	//	return key_contact_pairs_.size() * 2;
	//}

	// Constraint 1 of the coordinate-motion constraint
	// for each key contact pair, two key contact edges
	// n_key[constraint1_greater_index_] dot penrose_tangent_ > 0; n_key[1 - constraint1_greater_index_] dot penrose_tangent_ < 0
	// we use an epsilon	
	// f = - n_key[constraint1_greater_index_] dot penrose_tangent_ + epsilon <= 0
	// f = n_key[1 - constraint1_greater_index_] dot penrose_tangent_ + epsilon <= 0
	void KeyContactSide(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const;
	int GetKeyContactSideNum() const
	{
		return key_contact_pairs_.size() * 2;
	}

	// Constraint 2 of the coordinate-motion constraint
	// denote temp[i] = (n_key[i] * n_penrose) / (n_key[i] * penrose_tangent)
	// the constraint is temp[constraint1_greater_index_] >= temp[1-constraint1_greater_index_]
	// f = temp[1-constraint1_greater_index_] - temp[constraint1_greater_index_] <= 0
	void KeyContactRelation(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const;
	int GetKeyContactRelationNum() const
	{
		return key_contact_pairs_.size();
	}

	// for the rest of the contact planes, they should not block the disassembly motion
	// f = -(n_contact * relative_velocity)
	// we want f <= 0
	void NoBlocking(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const;
	int GetNoBlockingNum() const
	{
		return non_key_edge_ids_.size();
	}

	// n_key perpendicular to v_ij
	// f = n_key.dot(v_ij); v_ij is the relative velocity of the two key contact edges
	// we want f == 0
	void KeyContactNormalPerpendicularToRelativeVelocity(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const;
	int GetKeyContactNormalPerpendicularToRelativeVelocityNum() const
	{
		return key_contact_pairs_.size() * 2; // each pair has two constraints: one for each contact line endpoint
	}

	// tetrahedron volume >= 0
	// divide each shell block into 3 tetrahedrons, each tetrahedron is defined by 4 vertices
	// f = - tetrahedron_volume; we want f <= 0
	void AllTetrahedronVolume(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const;
	int GetAllTetrahedronVolumeNum() const
	{
		return 3 * base_surface_.GetBaseSurface()->n_faces(); // each face is a tetrahedron
	}

	//// f = sum_t || n_t - gradient(sdf(v_t)) ||
	//double FaceNormalDifference(Eigen::VectorXd& _gradient) const;

	// f = sdf(v_offset)
	// we want f <= 0
	void OffsetVertexInsideGlobalShape(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const;
	int GetOffsetVertexInsideGlobalShapeNum() const
	{
		// NOTE! we assume the mesh is triangular mesh
		// each face offset 3 vertices, so we have 3 * n_faces constraints
		return 3 * base_surface_.GetBaseSurface()->n_faces(); // each vertex has one constraint
	}

	// f = -sdf(v_top_vertex)
	// we want f <= 0
	void TopVertexOutsideGlobalShape(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const;
	int GetTopVertexOutsideGlobalShapeNum() const
	{
		return base_surface_.GetBaseSurface()->n_vertices(); // each vertex has one constraint
	}

	// f = n_key1 * n_key2 - cos_epsilon
	// we want f <= 0, i.e. , n_key1 and n_key2 are not too close to each other (epsilon = 0.45 (25degree))
	void KeyContactNormalAngle(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const;
	int GetKeyContactNormalAngleNum() const
	{
		return key_contact_pairs_.size(); // each pair has one constraint
	}

	// --------------------- objective function ---------------------

	// f = sum_v d(v)
	// try f = max d(v)
	double DistanceToGlobalShape(Eigen::VectorXd& _gradient) const;

	// try make key contact direction constraint as objective function
	// for each key contact pair, two key contact edges
	// each key contact edge:
	// f = sum_key max(-(n_key * n_penrose), 0); n_penrose is the allowed normal direction of penrose contact
	// we want f <= 0, so we minimize f
	//double KeyContactDirectionObjectiveFunction(Eigen::VectorXd& _gradient) const;

	double KeyContactSideObjectiveFunction(Eigen::VectorXd& _gradient) const;

	double KeyContactRelationObjectiveFunction(Eigen::VectorXd& _gradient) const;



	// -------------------- neccessary constraints --------------------
	// 1. offset_direction norm == 1
	// 2. edge perpendicular to offset_direction 
	// 
	// f = offset_direction.norm() - 1
	void OffsetDirectionNorm(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const;
	int GetOffsetDirectionNormNum() const
	{
		return edge_num_;
	}
	// f = edge_vector.dot(offset_direction)
	void EdgePerpendicularToOffsetDirection(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const;
	int GetEdgePerpendicularToOffsetDirectionNum() const
	{
		return edge_num_;
	}

	void GetInitialX(Eigen::VectorXd& _x) const;
	int GetParameterNum() const
	{
		return parameter_num_;
	}
	int GetBaseVertexNum() const
	{
		return base_vertex_num_;
	}
	int GetEdgeNum() const
	{
		return edge_num_;
	}

private:
	void GetHalfedge(int _edge_id, int _part_id, const ShellAssembly& _assembly, OpenMesh::HalfedgeHandle& _halfedge) const;
	int VertexIdToParameterId(int _vertex_id) const;
	int EdgeIdToParameterId(int _edge_id) const;

private:
	const ShellAssembly* initial_assembly_;
	const PartGraph* part_graph_; // the part graph of the base mesh, used to get part centers and velocities
	int distance_smooth_shape_id_; // used for distance to global shape
	const Discregrid::CubicLagrangeDiscreteGrid* distance_smooth_shape_; // used for distance to global shape
	int sdf_coarse_shape_id_;
	const Discregrid::CubicLagrangeDiscreteGrid* sdf_coarse_shape_;
	vector<Eigen::Vector3d> penrose_normal_;// allowed normal direction of key_contact_pairs_; direction must point from part0 to part1
	vector<Eigen::Vector3d> key_relative_velocity_; // relative velocity of key contact edges, direction point from part0 to part1
	vector<Eigen::Vector3d> penrose_tangent_; // key_relative_velocity_.cross(penrose_normal_)
	vector<int> constraint1_greater_index_;// key edge offset plane normal[constraint1_greater_index_] dot penrose_tangent_ > 0; (because each pair has only two key edges, constraint1_greater_index_ == 0 or 1)
	vector<array<int, 2>> key_contact_pairs_;
	vector<vector<OpenMesh::EdgeHandle>> key_edges_;// NOTE that the EdgeHandle is not the mesh in base_surface_ of this class, but in the base_surface of initial_assembly_
	vector<int> non_key_edge_ids_; // store the edge ids of non-key contact edges; you can use this index to access the edge info from ShellAssembly
	int base_vertex_num_;
	int edge_num_;
	int parameter_num_; // (base vertex num + edge num) * 3 (offset direction)

	BaseSurface base_surface_;
	ShellAssembly assembly_;

	// info for rotation search
	double lp_tolerance_;
	double tolerance_t_;
	double rank_tolerance_;
	double tolerance_equal_;
	Eigen::VectorXd target_packed_velocity_;// involve only dynamic nodes in the contact graph
};

