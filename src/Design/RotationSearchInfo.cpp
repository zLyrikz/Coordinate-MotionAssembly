#include "RotationSearchInfo.h"
#include "Disassembly\ContactGraph.h"
#include "Utility/HelpFunc.h"
using std::cout;
using std::endl;
RotationSearchInfo::RotationSearchInfo(const ShellAssembly* _initial_assembly, const PartGraph& _part_graph, 
	int _distance_smooth_shape_id, const Discregrid::CubicLagrangeDiscreteGrid* _distance_smooth_shape,
	int _sdf_coarse_shape_id, const Discregrid::CubicLagrangeDiscreteGrid* _sdf_coarse_shape, 
	const vector<Eigen::Vector3d>& _penrose_normal, const vector<Eigen::Vector3d>& _key_relative_velocity, const vector<Eigen::Vector3d>& _penrose_tangent, const vector<int>& _constraint1_greater_index, const vector<array<int, 2>>& key_contact_pairs, const vector<vector<OpenMesh::EdgeHandle>>& key_edges)
{
	coord_deform_info_ = new CoordinateDeformInfo(_initial_assembly, _part_graph,
		_distance_smooth_shape_id, _distance_smooth_shape,
		_sdf_coarse_shape_id, _sdf_coarse_shape,
		_penrose_normal, _key_relative_velocity, _penrose_tangent,
		_constraint1_greater_index,
		key_contact_pairs, key_edges);

	initial_assembly_ = _initial_assembly;
	part_graph_ = &_part_graph; // the part graph of the base mesh, used to get part centers and velocities
	distance_smooth_shape_id_ = _distance_smooth_shape_id;
	distance_smooth_shape_ = _distance_smooth_shape;
	sdf_coarse_shape_id_ = _sdf_coarse_shape_id;
	sdf_coarse_shape_ = _sdf_coarse_shape;
	penrose_normal_ = _penrose_normal;
	key_relative_velocity_ = _key_relative_velocity;
	penrose_tangent_ = _penrose_tangent; // key_relative_velocity_.cross(penrose_normal_); this is the tangent direction of the penrose contact plane
	constraint1_greater_index_ = _constraint1_greater_index;
	key_contact_pairs_ = key_contact_pairs;
	key_edges_ = key_edges;

	// find non_key contact edge ids
	// collecta all indices of key_edges_ for fast lookup
	std::set<int> key_edge_index;
	for (const auto& edges : key_edges_)
	{
		for (const auto& edge : edges)
		{
			key_edge_index.insert(edge.idx());
		}
	}
	const vector<ShellAssembly::EdgeInfo>& all_edge_info = *initial_assembly_->GetEdgeInfo();
	for (int iEdge = 0; iEdge < all_edge_info.size(); ++iEdge)
	{
		const ShellAssembly::EdgeInfo& edge_info = all_edge_info[iEdge];
		if (edge_info.state_ == ShellAssembly::CONTACT_EDGE)
		{
			// if the edge is a key contact edge, skip it
			bool is_key_contact_edge = false;
			if (key_edge_index.find(iEdge) != key_edge_index.end())
			{
				is_key_contact_edge = true; // this edge is a key contact edge
			}
			if (!is_key_contact_edge)
			{
				non_key_edge_ids_.push_back(iEdge);
			}
		}
	}


	base_vertex_num_ = initial_assembly_->GetBaseSurface()->GetBaseSurface()->n_vertices();
	edge_num_ = initial_assembly_->GetBaseSurface()->GetBaseSurface()->n_edges();
	parameter_num_ = key_contact_pairs_.size() * 2; // each key contact pair has two edges, each edge has one rotation angle parameter

	// initialize assembly (maunally deep copy the base surface)
	SetAssemblyModelToInitial();

	lp_tolerance_ = 1e-6;
	tolerance_t_ = 1e-6;
	rank_tolerance_ = 1e-6;
}

RotationSearchInfo::~RotationSearchInfo()
{
	if (coord_deform_info_ != nullptr)
	{
		delete coord_deform_info_;
		coord_deform_info_ = nullptr;
	}
}

void RotationSearchInfo::PrepareInfoForRotationSearch(double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_equal)
{
	coord_deform_info_->PrepareInfoForRotationSearch(_lp_tolerance, _tolerance_t, _rank_tolerance, _tolerance_equal);

	lp_tolerance_ = _lp_tolerance;
	tolerance_t_ = _tolerance_t;
	rank_tolerance_ = _rank_tolerance;
	tolerance_equal_ = _tolerance_equal;

	// ------------------------------------------------------
	// packed_velocity_:  the intented disassembly velocity of the parts to a packed vector that only dynamic nodes of the contact graph is included
	// To arrange packed_velocity_, we need to compute the part geometry, then construct the contact graph
	// ------------------------------------------------------

	BaseSurface base_surface;
	ShellAssembly assembly;
	GetAssemblyModel(base_surface, assembly);

	bool crop_collision = false;
	double offset_distance = 0.1;
	RenderElements render_elements;// not used
	assembly.ComputePartGeometry(offset_distance, crop_collision, render_elements);
	//assembly_.ComputePartGeometry(offset_distance, crop_collision, render_elements);
	vector<OpenPolyMesh> parts_geometry;
	assembly.GetPartGeometry(parts_geometry);
	//assembly_.GetPartGeometry(parts_geometry);
	// use ConvertOpenMeshToPolyMesh for testing
	vector<shared_ptr<PolyMesh<double>>> parts_geometry_PolyMeshtype;
	for (int iPart = 0; iPart < parts_geometry.size(); ++iPart)
	{
		shared_ptr<PolyMesh<double>> polyMesh = make_shared<PolyMesh<double>>();
		ConvertOpenMeshToPolyMesh(parts_geometry[iPart], *polyMesh);
		parts_geometry_PolyMeshtype.push_back(polyMesh);
	}

	// construct the contact graph
	shared_ptr<ContactGraph<double>> contact_graph;
	contact_graph = make_shared<ContactGraph<double>>();
	vector<bool> atboundary;
	atboundary.assign(parts_geometry_PolyMeshtype.size(), false);
	int fixed_part_id = 0; // set the first part as fixed part
	atboundary[fixed_part_id] = true;
	contact_graph->buildFromMeshes(parts_geometry_PolyMeshtype, atboundary, 1e-3);

	const std::vector<Eigen::Vector3d>& part_velocity = *part_graph_->GetPartVelocityPointer();

	target_packed_velocity_.setZero(contact_graph->dynamic_nodes.size() * 6);
	for (weak_ptr<ContactGraphNode<double>> DynamicNode : contact_graph->dynamic_nodes)
	{
		target_packed_velocity_[DynamicNode.lock()->dynamicID * 6] = part_velocity[DynamicNode.lock()->staticID][0] - part_velocity[fixed_part_id][0];
		target_packed_velocity_[DynamicNode.lock()->dynamicID * 6 + 1] = part_velocity[DynamicNode.lock()->staticID][1] - part_velocity[fixed_part_id][1];
		target_packed_velocity_[DynamicNode.lock()->dynamicID * 6 + 2] = part_velocity[DynamicNode.lock()->staticID][2] - part_velocity[fixed_part_id][2];
		target_packed_velocity_[DynamicNode.lock()->dynamicID * 6 + 3] = 0.0;
		target_packed_velocity_[DynamicNode.lock()->dynamicID * 6 + 4] = 0.0;
		target_packed_velocity_[DynamicNode.lock()->dynamicID * 6 + 5] = 0.0;

		if (DynamicNode.lock()->staticID == fixed_part_id)
		{
			cout << "!!!!!!!!!!ERROR!!!!!!!!!!!!!!! CoordinateDeformInfo::PrepareInfoForRotationSearch: error, fixed part is dynamic" << endl;
			assert(false);
		}
	}

}

void RotationSearchInfo::UpdateAssemblyModel(const Eigen::VectorXd& _x)
{
	const OpenPolyMesh* original_base_mesh = initial_assembly_->GetBaseSurface()->GetBaseSurface();
	OpenPolyMesh* base_mesh = base_surface_.GetBaseSurface_ToModify();
	
	const vector<Eigen::Vector3d>& original_offset_directions = *initial_assembly_->GetBaseSurface()->GetOffsetDirections();
	vector<Eigen::Vector3d> new_offset_directions = *base_surface_.GetOffsetDirections();

	// NOTICE that the angle is always relative to the original position of the edge, and original offset direction, not the current ones
	for (int iPair = 0; iPair < key_contact_pairs_.size(); ++iPair)
	{
		for (int iEdge = 0; iEdge < 2; ++iEdge)
		{
			const double& angle = _x[2 * iPair + iEdge]; // rotation angle around the rotation axis

			OpenMesh::EdgeHandle edge_handle = key_edges_[iPair][iEdge];
			int edge_id = edge_handle.idx();
			const Eigen::Vector3d& original_offset_direction = original_offset_directions[edge_id];
			Eigen::Vector3d rotation_axis = key_relative_velocity_[iPair].normalized();
			Eigen::AngleAxisd rotation(angle, rotation_axis);

			// rotate edge endpoints around the midpoint of the edge, around the rotation axis
			// find the new endpoint positions
			const auto& h_it = original_base_mesh->halfedge_handle(edge_handle, 0);
			const auto& v_to = original_base_mesh->point(original_base_mesh->to_vertex_handle(h_it));
			const auto& v_from = original_base_mesh->point(original_base_mesh->from_vertex_handle(h_it));
			Eigen::Vector3d edge_midpoint = 0.5 * (Eigen::Vector3d(v_to[0], v_to[1], v_to[2]) + Eigen::Vector3d(v_from[0], v_from[1], v_from[2]));

			Eigen::Vector3d v_to_eigen(v_to[0], v_to[1], v_to[2]);
			Eigen::Vector3d v_from_eigen(v_from[0], v_from[1], v_from[2]);
			Eigen::Vector3d new_v_to = rotation * (v_to_eigen - edge_midpoint) + edge_midpoint;
			Eigen::Vector3d new_v_from = rotation * (v_from_eigen - edge_midpoint) + edge_midpoint;

			OpenMesh::Vec3f new_v_to_openmesh(new_v_to[0], new_v_to[1], new_v_to[2]);
			OpenMesh::Vec3f new_v_from_openmesh(new_v_from[0], new_v_from[1], new_v_from[2]);

			base_mesh->set_point(base_mesh->to_vertex_handle(h_it), new_v_to_openmesh);
			base_mesh->set_point(base_mesh->from_vertex_handle(h_it), new_v_from_openmesh);


			// offset direction computation
			Eigen::Vector3d new_offset_direction = rotation * original_offset_direction;
			new_offset_directions[edge_id] = new_offset_direction;

			//// debug 
			//// check if the new offset direction is perpendicular to the new edge direction
			//Eigen::Vector3d new_edge_direction = new_v_to - new_v_from;
			//if (abs(new_edge_direction.dot(new_offset_direction)) > 1e-8)
			//{
			//	cout << "!!!!!!!!!!ERROR!!!!!!!!!!!!!!! CoordinateDeformInfo::PrepareInfoForRotationSearch: error, new offset direction is not perpendicular to new edge direction; abs(new_edge_direction.dot(new_offset_direction)) =" << endl;
			//	assert(false);
			//}
			//// check if new  contact plane normal is perpendicular to the relative velocity
			//Eigen::Vector3d new_contact_plane_normal = new_offset_direction.cross(new_edge_direction);
			//if (abs(new_contact_plane_normal.dot(key_relative_velocity_[iPair])) > 1e-8)
			//{
			//	cout << "!!!!!!!!!!ERROR!!!!!!!!!!!!!!! CoordinateDeformInfo::PrepareInfoForRotationSearch: error, new contact plane normal is not perpendicular to the relative velocity; abs(new_contact_plane_normal.dot(key_relative_velocity_[iPair])) =" << abs(new_contact_plane_normal.dot(key_relative_velocity_[iPair])) << endl;
			//	assert(false);
			//}
			
		}
	}
	base_mesh->update_face_normals();
	base_mesh->update_vertex_normals();
	base_surface_.SetOffsetDirections(new_offset_directions);
	RotationSearchInfo::EnforceContactParallelToRelativeVelocity(&assembly_, key_contact_pairs_, key_edges_, key_relative_velocity_);

	if (false)
	{

		// NOTICE that the angle is always relative to the original position of the edge, and original offset direction, not the current ones
		for (int iPair = 0; iPair < key_contact_pairs_.size(); ++iPair)
		{
			for (int iEdge = 0; iEdge < 2; ++iEdge)
			{
				const double& angle = _x[2 * iPair + iEdge]; // rotation angle around the rotation axis

				OpenMesh::EdgeHandle edge_handle = key_edges_[iPair][iEdge];
				int edge_id = edge_handle.idx();
				const Eigen::Vector3d& new_offset_direction = (*assembly_.GetBaseSurface()->GetOffsetDirections())[edge_id];
				Eigen::Vector3d rotation_axis = key_relative_velocity_[iPair].normalized();
				Eigen::AngleAxisd rotation(angle, rotation_axis);

				// rotate edge endpoints around the midpoint of the edge, around the rotation axis
				// find the new endpoint positions
				const auto& h_it = base_mesh->halfedge_handle(edge_handle, 0);
				const auto& new_v_to = base_mesh->point(base_mesh->to_vertex_handle(h_it));
				const auto& new_v_from = base_mesh->point(base_mesh->from_vertex_handle(h_it));
				Eigen::Vector3d new_v_to_eigen(new_v_to[0], new_v_to[1], new_v_to[2]);
				Eigen::Vector3d new_v_from_eigen(new_v_from[0], new_v_from[1], new_v_from[2]);

				// debug 
				// check if the new offset direction is perpendicular to the new edge direction
				Eigen::Vector3d new_edge_direction = new_v_to_eigen - new_v_from_eigen;
				if (abs(new_edge_direction.dot(new_offset_direction)) > 1e-8)
				{
					cout << "!!!!!!!!!!ERROR!!!!!!!!!!!!!!! CoordinateDeformInfo::PrepareInfoForRotationSearch: error, new offset direction is not perpendicular to new edge direction; abs(new_edge_direction.dot(new_offset_direction)) =" << endl;
					assert(false);
				}
				// check if new  contact plane normal is perpendicular to the relative velocity
				Eigen::Vector3d new_contact_plane_normal = new_offset_direction.cross(new_edge_direction);
				if (abs(new_contact_plane_normal.dot(key_relative_velocity_[iPair])) > 1e-8)
				{
					cout << "!!!!!!!!!!ERROR!!!!!!!!!!!!!!! CoordinateDeformInfo::PrepareInfoForRotationSearch: error, new contact plane normal is not perpendicular to the relative velocity; abs(new_contact_plane_normal.dot(key_relative_velocity_[iPair])) =" << abs(new_contact_plane_normal.dot(key_relative_velocity_[iPair])) << endl;
					assert(false);
				}

			}
		}
	}
}

void RotationSearchInfo::SetAssemblyModelToInitial()
{
	// initialize assembly (maunally deep copy the base surface)

	base_surface_ = *(initial_assembly_->GetBaseSurface());
	assembly_.Clear();
	assembly_.SetBaseSurface(&base_surface_);
	assembly_.SetParts(initial_assembly_->GetPartsFaces());
}

void RotationSearchInfo::GetAssemblyModel(BaseSurface& _base_surface, ShellAssembly& _assembly) const
{
	_base_surface = base_surface_;
	_assembly.Clear();
	_assembly.SetBaseSurface(&_base_surface);
	_assembly.SetParts(assembly_.GetPartsFaces());
}

void RotationSearchInfo::EnforceContactParallelToRelativeVelocity(ShellAssembly* _assembly_to_modify,
	const vector<array<int, 2>>& _key_contact_pairs, const vector<vector<OpenMesh::EdgeHandle>>& _key_edges, const vector<Eigen::Vector3d>& _key_relative_velocity)
{
	BaseSurface& base_surface = *(_assembly_to_modify->GetBaseSurface_ToModify());
	OpenPolyMesh& base_mesh = *(base_surface.GetBaseSurface_ToModify());

	vector<Eigen::Vector3d> new_offset_directions = *(base_surface.GetOffsetDirections());
	for (int iPair = 0; iPair < _key_contact_pairs.size(); ++iPair)
	{
		for (int iEdge = 0; iEdge < 2; ++iEdge)
		{
			OpenMesh::EdgeHandle edge_handle = _key_edges[iPair][iEdge];
			int edge_id = edge_handle.idx();
			const Eigen::Vector3d& offset_direction = (*(base_surface.GetOffsetDirections()))[edge_id];
			Eigen::Vector3d edge_vector;
			const auto& h_it = base_mesh.halfedge_handle(edge_handle, 0);
			const auto& v_to = base_mesh.point(base_mesh.to_vertex_handle(h_it));
			const auto& v_from = base_mesh.point(base_mesh.from_vertex_handle(h_it));
			edge_vector = Eigen::Vector3d(v_to[0], v_to[1], v_to[2]) - Eigen::Vector3d(v_from[0], v_from[1], v_from[2]);
			
			Eigen::Vector3d contact_plane_normal = offset_direction.cross(edge_vector);
			Eigen::Vector3d relative_velocity = _key_relative_velocity[iPair];
			double dot_product = contact_plane_normal.dot(relative_velocity) / (contact_plane_normal.norm() * relative_velocity.norm());
			if (abs(dot_product) > 1e-12)
			{
				// find the mimimum rotation angle to make the contact plane normal perpendicular to the relative velocity
				Eigen::Vector3d rotation_axis = contact_plane_normal.cross(relative_velocity).normalized();
				double rot_angle = asin(-dot_product);// sin(rotate angle) = sin(angle - pi/2) = -cos(angle) = -dot_product
				Eigen::AngleAxisd rotation(rot_angle, rotation_axis);

				Eigen::Vector3d new_offset_direction = rotation * offset_direction;
				new_offset_directions[edge_id] = new_offset_direction;

				// rotate edge endpoints around the midpoint of the edge, around the rotation axis
				// find the new endpoint positions
				Eigen::Vector3d edge_midpoint = 0.5 * (Eigen::Vector3d(v_to[0], v_to[1], v_to[2]) + Eigen::Vector3d(v_from[0], v_from[1], v_from[2]));
				Eigen::Vector3d v_to_eigen(v_to[0], v_to[1], v_to[2]);
				Eigen::Vector3d v_from_eigen(v_from[0], v_from[1], v_from[2]);
				Eigen::Vector3d new_v_to = rotation * (v_to_eigen - edge_midpoint) + edge_midpoint;
				Eigen::Vector3d new_v_from = rotation * (v_from_eigen - edge_midpoint) + edge_midpoint;
				OpenMesh::Vec3f new_v_to_openmesh(new_v_to[0], new_v_to[1], new_v_to[2]);
				OpenMesh::Vec3f new_v_from_openmesh(new_v_from[0], new_v_from[1], new_v_from[2]);
				base_mesh.set_point(base_mesh.to_vertex_handle(h_it), new_v_to_openmesh);
				base_mesh.set_point(base_mesh.from_vertex_handle(h_it), new_v_from_openmesh);


			}
		}
	}
	base_mesh.update_face_normals();
	base_mesh.update_vertex_normals();
	base_surface.SetOffsetDirections(new_offset_directions);

}

void RotationSearchInfo::GetInitialX(Eigen::VectorXd& _x) const
{
	_x.setZero(parameter_num_);
}
