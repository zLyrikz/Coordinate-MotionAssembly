#pragma once
#include "CoordinateDeformInfo.h"
#include "Modeling/PartGraph.h"
#include "Modeling/ShellAssembly.h"
#include "Render/RenderElements.h"
#include <Eigen/Core>
#include <Discregrid/All>
using std::vector;

// parameter is rotation angles around the relative velocity axis of key contact pairs
class RotationSearchInfo
{
public:
	// mostly simply copy from CoordinateDeformInfo, therefore some input info may not be used
	RotationSearchInfo(const ShellAssembly* _initial_assembly, const PartGraph& _part_graph,
		int _distance_smooth_shape_id, const Discregrid::CubicLagrangeDiscreteGrid* _distance_smooth_shape,
		int _sdf_coarse_shape_id, const Discregrid::CubicLagrangeDiscreteGrid* _sdf_coarse_shape,
		const vector<Eigen::Vector3d>& _penrose_normal, const vector<Eigen::Vector3d>& _key_relative_velocity, const vector<Eigen::Vector3d>& _penrose_tangent,
		const vector<int>& _constraint1_greater_index,
		const vector<array<int, 2>>& key_contact_pairs, const vector<vector<OpenMesh::EdgeHandle>>& key_edges);
	~RotationSearchInfo();
	// also copy from CoordinateDeformInfo
	void PrepareInfoForRotationSearch(double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_equal);
	const Eigen::VectorXd* GetTargetPackedVelocity() const { return &target_packed_velocity_; }
	double GetToleranceT() const { return tolerance_t_; }
	double GetLpTolerance() const { return lp_tolerance_; }
	double GetRankTolerance() const { return rank_tolerance_; }
	double GetToleranceEqual() const { return tolerance_equal_; }

	// assembly model parameter:  rotation angles around the relative velocity axis of key contact pairs
	void UpdateAssemblyModel(const Eigen::VectorXd& _x);
	void SetAssemblyModelToInitial();
	void GetAssemblyModel(BaseSurface& _base_surface, ShellAssembly& _assembly) const;
	ShellAssembly* GetAssemblyModel_ToModify() { return &assembly_; }
	const BaseSurface* GetBaseSurface() const { return &base_surface_; }
	const ShellAssembly* GetInitialAssemblyModel() const { return initial_assembly_; }
	vector<Eigen::Vector3d>* GetPenroseNormal() { return &penrose_normal_; }// not const, allow modification of it
	
	// enforce the contact plane normal of key contact edges to be perpendicular to the relative velocity
	static void EnforceContactParallelToRelativeVelocity(ShellAssembly* _assembly_to_modify, 
		const vector<array<int, 2>>& _key_contact_pairs, const vector<vector<OpenMesh::EdgeHandle>>& _key_edges, const vector<Eigen::Vector3d>& _key_relative_velocity);

	// constraints for rotation search
	// ------------------------------------------------------
	// function value and gradient ALL from CoordinateDeformInfo
	// ------------------------------------------------------

	// --------------------- constraints ---------------------

	
	void KeyContactSide(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const { coord_deform_info_->KeyContactSide(_f, _jacobian); }
	int GetKeyContactSideNum() const { return coord_deform_info_->GetKeyContactSideNum(); }

	void KeyContactRelation(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const { coord_deform_info_->KeyContactRelation(_f, _jacobian); }
	int GetKeyContactRelationNum() const{	return coord_deform_info_->GetKeyContactRelationNum();	}

	void NoBlocking(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const { coord_deform_info_->NoBlocking(_f, _jacobian); }
	int GetNoBlockingNum() const { return coord_deform_info_->GetNoBlockingNum(); }

	void KeyContactNormalPerpendicularToRelativeVelocity(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const { coord_deform_info_->KeyContactNormalPerpendicularToRelativeVelocity(_f, _jacobian); }
	int GetKeyContactNormalPerpendicularToRelativeVelocityNum() const { return coord_deform_info_->GetKeyContactNormalPerpendicularToRelativeVelocityNum(); }

	void AllTetrahedronVolume(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const { coord_deform_info_->AllTetrahedronVolume(_f, _jacobian); }
	int GetAllTetrahedronVolumeNum() const { return coord_deform_info_->GetAllTetrahedronVolumeNum(); }

	void OffsetVertexInsideGlobalShape(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const { coord_deform_info_->OffsetVertexInsideGlobalShape(_f, _jacobian); }
	int GetOffsetVertexInsideGlobalShapeNum() const { return coord_deform_info_->GetOffsetVertexInsideGlobalShapeNum(); }

	void TopVertexOutsideGlobalShape(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const { coord_deform_info_->TopVertexOutsideGlobalShape(_f, _jacobian); }
	int GetTopVertexOutsideGlobalShapeNum() const { return coord_deform_info_->GetTopVertexOutsideGlobalShapeNum(); }

	void KeyContactNormalAngle(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const { coord_deform_info_->KeyContactNormalAngle(_f, _jacobian); }
	int GetKeyContactNormalAngleNum() const { return coord_deform_info_->GetKeyContactNormalAngleNum(); }

	// --------------------- objective function ---------------------

	double DistanceToGlobalShape(Eigen::VectorXd& _gradient) const { return coord_deform_info_->DistanceToGlobalShape(_gradient); }

	double KeyContactSideObjectiveFunction(Eigen::VectorXd& _gradient) const { return coord_deform_info_->KeyContactSideObjectiveFunction(_gradient); }

	double KeyContactRelationObjectiveFunction(Eigen::VectorXd& _gradient) const { return coord_deform_info_->KeyContactRelationObjectiveFunction(_gradient); }



	// -------------------- neccessary constraints --------------------

	void OffsetDirectionNorm(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const { coord_deform_info_->OffsetDirectionNorm(_f, _jacobian); }
	int GetOffsetDirectionNormNum() const
	{
		return edge_num_;
	}
	// f = edge_vector.dot(offset_direction)
	void EdgePerpendicularToOffsetDirection(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const { coord_deform_info_->EdgePerpendicularToOffsetDirection(_f, _jacobian); }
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
	CoordinateDeformInfo* coord_deform_info_; // used for some utility functions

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

