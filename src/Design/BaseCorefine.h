#pragma once
#include "Modeling/PartGraph.h"
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
#include <Eigen/Core>

typedef OpenMesh::PolyMesh_ArrayKernelT<>  OpenPolyMesh;
using std::vector;

class BaseCorefine
{
public:
	BaseCorefine(const PartGraph* partGraph, OpenPolyMesh& _base_mesh) : partGraph_(partGraph), base_mesh_(_base_mesh) {};
	~BaseCorefine() = default;

	// DefaultNormal corresponds to the SpacePartition::ComputePartitioning_DefaultNormal choice of normal
	void Corfine_DefaultNormal(const Eigen::Vector3d& _plane_center = Eigen::Vector3d::Zero());


private:
	const PartGraph* partGraph_;

	OpenPolyMesh& base_mesh_;
};

