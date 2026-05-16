#pragma once
#include "DesignParameters.h"
#include "Modeling/ShellAssembly.h"
#include "Modeling/BaseSurface.h"
#include <vector>
#include <Eigen/Core>
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
#include <igl/embree/EmbreeIntersector.h>
#include <igl/AABB.h>
//#include <OpenMesh/Core/Mesh/TriMesh_ArrayKernelT.hh>
//typedef OpenMesh::TriMesh_ArrayKernelT<>   TriMesh;
typedef OpenMesh::PolyMesh_ArrayKernelT<>  OpenPolyMesh;
class MergeJoint
{
public:
    MergeJoint(const vector<vector<array<ContactSquare, 2>>>* _contacts, const BaseSurface* base_surface, 
        const ShellAssembly* shell_assembly, const vector<OpenPolyMesh>* _initial_parts, double _CSG_tolerance);
	~MergeJoint();

	void Merge(RenderElements* _render = nullptr, bool _log_info = false);
	void GetMergedPartsGeometry(vector<OpenPolyMesh>& _merged_parts) const { _merged_parts = merged_parts_geometry_; }

	int TestBuildJointGeometry(vector<vector<OpenPolyMesh>>& _joint_geometry, RenderElements* _render = nullptr, bool _log_info = false) const;

private:
	// for a contact square pair, extend along the relative velocity(horizontal) direction so that they have same length, and the intersect with the part to merge
	//                      extend along vertical direction so that they intersect, or reach infinite
	// then we have a joint geometry
	// we substract the joint geometry from one part, and union it to the other part
    // 
    // output code:
	// return 1 if success
	// -1 if one square's forward or backward ray no intersection with base surface
	int BuildJointGeometry(const vector<vector<array<ContactSquare, 2>>>& _joint, vector<vector<OpenPolyMesh>>& _joint_geometry, RenderElements* _render = nullptr, bool _log_info = false) const;

	// this extend the contact l_forward and l_back, so that 
	// 1. the square has overlap with the contact edges polyline
	// 2. the two squares have the same forward and backward length
	// also extend the l_up and l_down so that the two squares have the same height
	bool ExtendContactSquares(vector<vector<array<ContactSquare, 2>>>& _extended_contacts, bool _log_info = false) const;

private:
    const BaseSurface* base_surface_;
    const ShellAssembly* shell_assembly_;
    const vector<vector<array<ContactSquare, 2>>>* contacts_;
    const vector<OpenPolyMesh>* initial_parts_;  
	double CSG_tolerance_;
	
	//igl::embree::EmbreeIntersector base_surface_intersector_;
	//vector<OpenPolyMesh> triangular_initial_parts_;
	//vector<OpenPolyMesh> initial_part_top_surfaces_;
 //   vector<igl::AABB<Eigen::MatrixXd, 3>> initial_top_surfaces_tree_;


    vector<OpenPolyMesh> merged_parts_geometry_;

public:
	// for debug
	OpenPolyMesh part_;
	OpenPolyMesh joint_;
	OpenPolyMesh intersection_;

};