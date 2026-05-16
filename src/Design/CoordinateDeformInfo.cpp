#include "CoordinateDeformInfo.h"
#include "Disassembly\ContactGraph.h"
#include "Utility/HelpFunc.h"
#include <autodiff/reverse/var.hpp>
#include <autodiff/reverse/var/eigen.hpp>
#include <autodiff/forward/real.hpp>
#include <autodiff/forward/real/eigen.hpp>
#include <finitediff.hpp>
#include <map>
using std::cout;
using std::endl;
CoordinateDeformInfo::CoordinateDeformInfo(const ShellAssembly* _initial_assembly, const PartGraph& _part_graph,
	int _distance_smooth_shape_id,  const Discregrid::CubicLagrangeDiscreteGrid* _distance_smooth_shape,
	int _sdf_coarse_shape_id, const Discregrid::CubicLagrangeDiscreteGrid* _sdf_coarse_shape,
	const vector<Eigen::Vector3d>& _penrose_normal, const vector<Eigen::Vector3d>& _key_relative_velocity, const vector<Eigen::Vector3d>& _penrose_tangent,
	const vector<int>& _constraint1_greater_index,
	const vector<array<int, 2>>& key_contact_pairs, const vector<vector<OpenMesh::EdgeHandle>>& key_edges)
{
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
	parameter_num_ = base_vertex_num_ * 3 + edge_num_ * 3; // base surface vertex coordinate + edge offset directions

	SetAssemblyModelToInitial();
}

CoordinateDeformInfo::~CoordinateDeformInfo()
{
}

void CoordinateDeformInfo::PrepareInfoForRotationSearch(double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_equal)
{
	lp_tolerance_ = _lp_tolerance;
	tolerance_t_ = _tolerance_t;
	rank_tolerance_ = _rank_tolerance;
	tolerance_equal_ = _tolerance_equal;

	// ------------------------------------------------------
	// packed_velocity_:  the intented disassembly velocity of the parts to a packed vector that only dynamic nodes of the contact graph is included
	// To arrange packed_velocity_, we need to compute the part geometry, then construct the contact graph
	// ------------------------------------------------------

	bool crop_collision = false;
	double offset_distance = 0.1;
	RenderElements render_elements;// not used
	assembly_.ComputePartGeometry(offset_distance, crop_collision, render_elements);
	vector<OpenPolyMesh> parts_geometry;
	assembly_.GetPartGeometry(parts_geometry);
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

void CoordinateDeformInfo::OffsetVertex(vector<vector<OpenMesh::Vec3f>>& _offset_vertex, double _offset_distance) const
{
	double smallest_offset = 0.005; // smallest offset inward from the surface
	double offset_distance = _offset_distance;

	const OpenPolyMesh& base_mesh = *base_surface_.GetBaseSurface();
	int num_constraint = GetOffsetVertexInsideGlobalShapeNum();

	// Ensure that the lambda function returns the correct type
	std::function<autodiff::VectorXreal(const autodiff::VectorXreal&)> offset_vertex_function = [&](const autodiff::VectorXreal& _x) -> autodiff::VectorXreal {
		// _x << left_vertex, middle_vertex, right_vertex, offset_vector_left, offset_vector_right;
		autodiff::Vector3real left_vertex, middle_vertex, right_vertex, offset_vector_left, offset_vector_right;
		// Extract the parameters from _x
		left_vertex << _x[0], _x[1], _x[2];
		middle_vertex << _x[3], _x[4], _x[5];
		right_vertex << _x[6], _x[7], _x[8];
		offset_vector_left << _x[9], _x[10], _x[11];
		offset_vector_right << _x[12], _x[13], _x[14];

		autodiff::Vector3real edge_vector_left;
		edge_vector_left <<
			middle_vertex[0] - left_vertex[0],
			middle_vertex[1] - left_vertex[1],
			middle_vertex[2] - left_vertex[2];
		autodiff::Vector3real edge_vector_right;
		edge_vector_right <<
			right_vertex[0] - middle_vertex[0],
			right_vertex[1] - middle_vertex[1],
			right_vertex[2] - middle_vertex[2];

		// Compute the offset vertex based on the input parameters
		autodiff::Vector3real normal_left = edge_vector_left.cross(offset_vector_left);
		autodiff::Vector3real normal_right = edge_vector_right.cross(offset_vector_right);
		autodiff::Vector3real intersection_line = normal_right.cross(normal_left);// this order should make line pointing inward the face
		intersection_line.normalize();

		autodiff::Vector3real offset_vertex = middle_vertex + intersection_line * offset_distance;
		autodiff::VectorXreal result(3);
		result << offset_vertex[0], offset_vertex[1], offset_vertex[2]; // Populate result with offset vertex values
		return result;
		};

	_offset_vertex.clear();
	for (auto f_it = base_mesh.faces_begin(); f_it != base_mesh.faces_end(); ++f_it)
	{
		int count_vertex = 0;
		_offset_vertex.push_back(vector<OpenMesh::Vec3f>());
		for (auto v_it = base_mesh.cfv_ccwiter(*f_it); v_it.is_valid(); ++v_it)
		{
			autodiff::VectorXreal related_parameters(15);

			// compute the intersection line of the two offset faces!!!!!!!!!! this is somehow not easy
			// get the two halfedges of the vertex that is in the face
			OpenMesh::SmartHalfedgeHandle hafledge_left;
			OpenMesh::SmartHalfedgeHandle hafledge_right;
			for (auto h_it = base_mesh.cfh_ccwbegin(*f_it); h_it != base_mesh.cfh_ccwend(*f_it); ++h_it)
			{
				if (base_mesh.to_vertex_handle(*h_it) == *v_it)
				{
					hafledge_left = *h_it;
					hafledge_right = base_mesh.next_halfedge_handle(*h_it);
					assert(base_mesh.from_vertex_handle(hafledge_right) == base_mesh.to_vertex_handle(hafledge_left));
					break;
				}
			}

			int edge_left_id = base_mesh.edge_handle(hafledge_left).idx();
			int edge_right_id = base_mesh.edge_handle(hafledge_right).idx();
			const OpenMesh::VertexHandle& left_vertex_handle = base_mesh.from_vertex_handle(hafledge_left);
			const OpenMesh::VertexHandle& middle_vertex_handle = *v_it;
			const OpenMesh::VertexHandle& right_vertex_handle = base_mesh.to_vertex_handle(hafledge_right);

			related_parameters <<
				base_mesh.point(left_vertex_handle)[0], base_mesh.point(left_vertex_handle)[1], base_mesh.point(left_vertex_handle)[2],
				base_mesh.point(middle_vertex_handle)[0], base_mesh.point(middle_vertex_handle)[1], base_mesh.point(middle_vertex_handle)[2],
				base_mesh.point(right_vertex_handle)[0], base_mesh.point(right_vertex_handle)[1], base_mesh.point(right_vertex_handle)[2],
				base_surface_.GetOffsetDirections()->at(edge_left_id)[0], base_surface_.GetOffsetDirections()->at(edge_left_id)[1], base_surface_.GetOffsetDirections()->at(edge_left_id)[2],
				base_surface_.GetOffsetDirections()->at(edge_right_id)[0], base_surface_.GetOffsetDirections()->at(edge_right_id)[1], base_surface_.GetOffsetDirections()->at(edge_right_id)[2];



			autodiff::VectorXreal vertex_offset;                              // the output vector F = f(x) evaluated together with Jacobian matrix below
			Eigen::MatrixXd J_vertex_offset2related_parameters = autodiff::jacobian(offset_vertex_function, wrt(related_parameters), autodiff::at(related_parameters), vertex_offset);

			Eigen::Vector3d grad_sdf2vertex_offset;
			Eigen::Vector3d vertex_offset_eigen(vertex_offset[0].val(), vertex_offset[1].val(), vertex_offset[2].val());
			double sdf = sdf_coarse_shape_->interpolate(sdf_coarse_shape_id_, vertex_offset_eigen, &grad_sdf2vertex_offset);


			_offset_vertex.back().push_back(OpenMesh::Vec3f(vertex_offset[0].val(), vertex_offset[1].val(), vertex_offset[2].val()));

			count_vertex++;
		}
		assert(count_vertex == 3); // each face should have 3 vertices



	}
}

void CoordinateDeformInfo::UpdateAssemblyModel(const Eigen::VectorXd& _x)
{
	OpenPolyMesh* base_mesh = base_surface_.GetBaseSurface_ToModify();

	// x consists of:
	// 1. base surface vertex coordinate, size = base surface vertex number * 3
	// 2. edge offset directions, size = base surface edge number * 3
	int vertex_size = base_vertex_num_ * 3;
	int edge_size = edge_num_ * 3;
	if (_x.size() != vertex_size + edge_size)
	{
		std::cerr << "Error: CoordinateDeformInfo::UpdateAssemblyModel: x size does not match!" << std::endl;
		return;
	}
	// update base surface vertex coordinate
	for (int i = 0; i < base_vertex_num_; ++i)
	{
		OpenMesh::Vec3f vertex_coord(_x[i * 3], _x[i * 3 + 1], _x[i * 3 + 2]);
		base_mesh->set_point(base_mesh->vertex_handle(i), vertex_coord);
	}
	base_mesh->update_face_normals();
	base_mesh->update_vertex_normals();

	// update edge offset directions
	vector<Eigen::Vector3d> offset_directions;
	for (int i = 0; i < edge_num_; ++i)
	{
		Eigen::Vector3d offset_direction(_x[vertex_size + i * 3], _x[vertex_size + i * 3 + 1], _x[vertex_size + i * 3 + 2]);
		offset_directions.push_back(offset_direction); 
	}
	base_surface_.SetOffsetDirections(offset_directions);

}

void CoordinateDeformInfo::SetAssemblyModelToInitial()
{
	// initialize assembly (maunally deep copy the base surface)

	base_surface_ = *(initial_assembly_->GetBaseSurface());
	assembly_.Clear();
	assembly_.SetBaseSurface(&base_surface_);
	assembly_.SetParts(initial_assembly_->GetPartsFaces());
}

void CoordinateDeformInfo::GetAssemblyModel(BaseSurface& _base_surface, ShellAssembly& _assembly) const
{
	_base_surface = base_surface_;
	_assembly.Clear();
	_assembly.SetBaseSurface(&_base_surface);
	_assembly.SetParts(assembly_.GetPartsFaces());
}

//void CoordinateDeformInfo::KeyContactDirection(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const
//{
//	// halfedge_of_part_i cross product offset_direction is contact normal direction from part_j to part_i itself.
//	const OpenPolyMesh* base_mesh = base_surface_.GetBaseSurface();
//
//	int num_constraint = key_contact_pairs_.size() * 2; // each pair has two constraints: one for each contact line endpoint
//	_f.setZero(num_constraint);
//	_jacobian.setZero(num_constraint, parameter_num_);
//
//	// f = -(edge.nomalize() x offset_direction) * penrose_normal
//	for (int iPair = 0; iPair < key_contact_pairs_.size(); ++iPair)
//	{
//		const auto& pair = key_contact_pairs_[iPair];
//		int part0_id = pair[0];
//		int part1_id = pair[1];
//
//		if (key_edges_[iPair].size() != 2)
//		{
//			std::cout << "!!!!!!WARNING: CoordinateDeformInfo::KeyContactDirection: num_constraint was computed as key_edges_[iPair].size() == 2, while in fact it is not, key_edges_[iPair].size() = "<< key_edges_[iPair].size() << std::endl;
//		}
//
//		for (int iEdge = 0; iEdge < key_edges_[iPair].size(); ++iEdge)
//		{
//
//			OpenMesh::HalfedgeHandle halfedge1;
//			int edge_id = key_edges_[iPair][iEdge].idx();
//			GetHalfedge(edge_id, part1_id, assembly_, halfedge1);
//			
//			const OpenMesh::VertexHandle from_vertex_handle = base_mesh->from_vertex_handle(halfedge1);
//			const OpenMesh::VertexHandle to_vertex_handle = base_mesh->to_vertex_handle(halfedge1);
//			const auto& from_vertex = base_mesh->point(from_vertex_handle);
//			const auto& to_vertex = base_mesh->point(to_vertex_handle);
//			const auto& offset_direction = base_surface_.GetOffsetDirections()->at(edge_id);
//
//			//  is the contact normal direction from part1 to part0
//			autodiff::ArrayXvar related_parameters(9);
//			related_parameters <<
//				from_vertex[0], from_vertex[1], from_vertex[2],
//				to_vertex[0], to_vertex[1], to_vertex[2],
//				offset_direction[0], offset_direction[1], offset_direction[2];
//			autodiff::Vector3var edge_vector;
//			edge_vector <<
//				related_parameters[3] - related_parameters[0],
//				related_parameters[4] - related_parameters[1],
//				related_parameters[5] - related_parameters[2];
//			edge_vector.normalize();
//			autodiff::Vector3var offset_vector;
//			offset_vector <<
//				related_parameters[6], related_parameters[7], related_parameters[8];
//			autodiff::Vector3var contact_normal;// because halfedge belongs to part1, this normal point from part0 to part1
//			contact_normal = edge_vector.cross(offset_vector);
//			contact_normal.normalize();
//			autodiff::var normal_dot = contact_normal.dot(penrose_normal_[iPair]);
//			
//			// notice that we convert sign of normal_dot to negative, becasue we want constraint as f<= 0
//			int constraint_index = iPair * 2 + iEdge;
//			_f[constraint_index] = -double(normal_dot);
//
//			//cout << "KeyContactDirection f = " << _f[constraint_index] << endl;
//
//			// compute jacobian
//			Eigen::VectorXd local_gradient = autodiff::gradient(normal_dot, related_parameters);
//			int from_vertex_parameter_id = VertexIdToParameterId(from_vertex_handle.idx());
//			int to_vertex_parameter_id = VertexIdToParameterId(to_vertex_handle.idx());
//			int edge_paramter_id = EdgeIdToParameterId(edge_id);
//			_jacobian(constraint_index, from_vertex_parameter_id) += -local_gradient[0];
//			_jacobian(constraint_index, from_vertex_parameter_id + 1) += -local_gradient[1];
//			_jacobian(constraint_index, from_vertex_parameter_id + 2) += -local_gradient[2];
//			_jacobian(constraint_index, to_vertex_parameter_id) += -local_gradient[3];
//			_jacobian(constraint_index, to_vertex_parameter_id + 1) += -local_gradient[4];
//			_jacobian(constraint_index, to_vertex_parameter_id + 2) += -local_gradient[5];
//			_jacobian(constraint_index, edge_paramter_id) += -local_gradient[6];
//			_jacobian(constraint_index, edge_paramter_id + 1) += -local_gradient[7];
//			_jacobian(constraint_index, edge_paramter_id + 2) += -local_gradient[8];
//		
//		}
//	}
//
//}

void CoordinateDeformInfo::KeyContactSide(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const
{
	// halfedge_of_part_i cross product offset_direction is contact normal direction from part_j to part_i itself.
	const OpenPolyMesh* base_mesh = base_surface_.GetBaseSurface();

	const double epsilon = 0.001; // a small positive value to ensure the side of the key contact edge

	int num_constraint = GetKeyContactSideNum();
	_f.setZero(num_constraint);
	_jacobian.setZero(num_constraint, parameter_num_);

	// f = - n_key[constraint1_greater_index_] dot penrose_tangent_ + epsilon
	// f = n_key[1 - constraint1_greater_index_] dot penrose_tangent_ + epsilon
	for (int iPair = 0; iPair < key_contact_pairs_.size(); ++iPair)
	{
		const auto& pair = key_contact_pairs_[iPair];
		int part0_id = pair[0];
		int part1_id = pair[1];

		if (key_edges_[iPair].size() != 2)
		{
			std::cout << "!!!!!!WARNING: CoordinateDeformInfo::KeyContactSide: num_constraint was computed as key_edges_[iPair].size() == 2, while in fact it is not, key_edges_[iPair].size() = " << key_edges_[iPair].size() << std::endl;
		}

		for (int iEdge = 0; iEdge < key_edges_[iPair].size(); ++iEdge)
		{

			OpenMesh::HalfedgeHandle halfedge1;
			int edge_id = key_edges_[iPair][iEdge].idx();
			GetHalfedge(edge_id, part1_id, assembly_, halfedge1);

			const OpenMesh::VertexHandle from_vertex_handle = base_mesh->from_vertex_handle(halfedge1);
			const OpenMesh::VertexHandle to_vertex_handle = base_mesh->to_vertex_handle(halfedge1);
			const auto& from_vertex = base_mesh->point(from_vertex_handle);
			const auto& to_vertex = base_mesh->point(to_vertex_handle);
			const auto& offset_direction = base_surface_.GetOffsetDirections()->at(edge_id);

			//  is the contact normal direction from part1 to part0
			autodiff::ArrayXvar related_parameters(9);
			related_parameters <<
				from_vertex[0], from_vertex[1], from_vertex[2],
				to_vertex[0], to_vertex[1], to_vertex[2],
				offset_direction[0], offset_direction[1], offset_direction[2];
			autodiff::Vector3var edge_vector;
			edge_vector <<
				related_parameters[3] - related_parameters[0],
				related_parameters[4] - related_parameters[1],
				related_parameters[5] - related_parameters[2];
			edge_vector.normalize();
			autodiff::Vector3var offset_vector;
			offset_vector <<
				related_parameters[6], related_parameters[7], related_parameters[8];
			autodiff::Vector3var contact_normal;// because halfedge belongs to part1, this normal point from part0 to part1
			contact_normal = edge_vector.cross(offset_vector);
			contact_normal.normalize();
			autodiff::var normal_dot = contact_normal.dot(penrose_tangent_[iPair]);

			// notice that we convert sign of normal_dot to negative, becasue we want constraint as f<= 0
			int constraint_index = iPair * 2 + iEdge;

			if (iEdge == constraint1_greater_index_[iPair])
			{
				// n_key[constraint1_greater_index_] dot penrose_tangent_ > 0
				_f[constraint_index] = -double(normal_dot) + epsilon;
			}
			else
			{
				// n_key[1 - constraint1_greater_index_] dot penrose_tangent_ < 0
				_f[constraint_index] = double(normal_dot) + epsilon;
			}

			//cout << "KeyContactDirection f = " << _f[constraint_index] << endl;

			// compute jacobian
			Eigen::VectorXd local_gradient = autodiff::gradient(normal_dot, related_parameters);
			int from_vertex_parameter_id = VertexIdToParameterId(from_vertex_handle.idx());
			int to_vertex_parameter_id = VertexIdToParameterId(to_vertex_handle.idx());
			int edge_paramter_id = EdgeIdToParameterId(edge_id);
			_jacobian(constraint_index, from_vertex_parameter_id) += local_gradient[0];
			_jacobian(constraint_index, from_vertex_parameter_id + 1) += local_gradient[1];
			_jacobian(constraint_index, from_vertex_parameter_id + 2) += local_gradient[2];
			_jacobian(constraint_index, to_vertex_parameter_id) += local_gradient[3];
			_jacobian(constraint_index, to_vertex_parameter_id + 1) += local_gradient[4];
			_jacobian(constraint_index, to_vertex_parameter_id + 2) += local_gradient[5];
			_jacobian(constraint_index, edge_paramter_id) += local_gradient[6];
			_jacobian(constraint_index, edge_paramter_id + 1) += local_gradient[7];
			_jacobian(constraint_index, edge_paramter_id + 2) += local_gradient[8];

			if (iEdge == constraint1_greater_index_[iPair])
			{
				_jacobian.row(constraint_index) *= -1.0;
			}

		}
	}
}

void CoordinateDeformInfo::KeyContactRelation(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const
{
	// for each key contact pair, the two key contact edges should have the same offset direction
	const OpenPolyMesh* base_mesh = base_surface_.GetBaseSurface();
	int num_constraint = GetKeyContactRelationNum();
	_f.setZero(num_constraint);
	_jacobian.setZero(num_constraint, parameter_num_);

	for (int iPair = 0; iPair < key_contact_pairs_.size(); ++iPair)
	{
		const auto& pair = key_contact_pairs_[iPair];
		int part0_id = pair[0];
		int part1_id = pair[1];

		if (key_edges_[iPair].size() != 2)
		{
			std::cout << "!!!!!!WARNING: CoordinateDeformInfo::KeyContactRelation: num_constraint was computed as key_edges_[iPair].size() == 2, while in fact it is not, key_edges_[iPair].size() = " << key_edges_[iPair].size() << std::endl;
		}

		OpenMesh::HalfedgeHandle halfedge11;
		int edge1_id = key_edges_[iPair][constraint1_greater_index_[iPair]].idx();
		GetHalfedge(edge1_id, part1_id, assembly_, halfedge11);
		OpenMesh::HalfedgeHandle halfedge21;
		int edge2_id = key_edges_[iPair][1 - constraint1_greater_index_[iPair]].idx();
		GetHalfedge(edge2_id, part1_id, assembly_, halfedge21);

		const OpenMesh::VertexHandle from_vertex_handle1 = base_mesh->from_vertex_handle(halfedge11);
		const OpenMesh::VertexHandle to_vertex_handle1 = base_mesh->to_vertex_handle(halfedge11);
		const auto& from_vertex1 = base_mesh->point(from_vertex_handle1);
		const auto& to_vertex1 = base_mesh->point(to_vertex_handle1);
		const auto& offset_direction1 = base_surface_.GetOffsetDirections()->at(edge1_id);
		const OpenMesh::VertexHandle from_vertex_handle2 = base_mesh->from_vertex_handle(halfedge21);
		const OpenMesh::VertexHandle to_vertex_handle2 = base_mesh->to_vertex_handle(halfedge21);
		const auto& from_vertex2 = base_mesh->point(from_vertex_handle2);
		const auto& to_vertex2 = base_mesh->point(to_vertex_handle2);
		const auto& offset_direction2 = base_surface_.GetOffsetDirections()->at(edge2_id);

		//  is the contact normal direction from part1 to part0
		autodiff::ArrayXvar related_parameters(18);
		related_parameters <<
			from_vertex1[0], from_vertex1[1], from_vertex1[2],
			to_vertex1[0], to_vertex1[1], to_vertex1[2],
			offset_direction1[0], offset_direction1[1], offset_direction1[2],
			from_vertex2[0], from_vertex2[1], from_vertex2[2],
			to_vertex2[0], to_vertex2[1], to_vertex2[2],
			offset_direction2[0], offset_direction2[1], offset_direction2[2];

		autodiff::Vector3var edge_vector1;
		edge_vector1 <<
			related_parameters[3] - related_parameters[0],
			related_parameters[4] - related_parameters[1],
			related_parameters[5] - related_parameters[2];
		edge_vector1.normalize();
		autodiff::Vector3var edge_vector2;
		edge_vector2 <<
			related_parameters[12] - related_parameters[9],
			related_parameters[13] - related_parameters[10],
			related_parameters[14] - related_parameters[11];

		autodiff::Vector3var offset_vector1;
		offset_vector1 <<
			related_parameters[6], related_parameters[7], related_parameters[8];
		autodiff::Vector3var offset_vector2;
		offset_vector2 <<
			related_parameters[15], related_parameters[16], related_parameters[17];
		autodiff::Vector3var contact_normal1;// because halfedge belongs to part1, this normal point from part0 to part1
		contact_normal1 = edge_vector1.cross(offset_vector1);
		contact_normal1.normalize();
		autodiff::Vector3var contact_normal2;// because halfedge belongs to part1, this normal point from part0 to part1
		contact_normal2 = edge_vector2.cross(offset_vector2);
		contact_normal2.normalize();

		autodiff::var temp1 = contact_normal1.dot(penrose_normal_[iPair]) / contact_normal1.dot(penrose_tangent_[iPair]);
		autodiff::var temp2 = contact_normal2.dot(penrose_normal_[iPair]) / contact_normal2.dot(penrose_tangent_[iPair]);
		autodiff::var f = temp2 - temp1;

		// notice that we convert sign of normal_dot to negative, becasue we want constraint as f<= 0
		int constraint_index = iPair;
		_f[constraint_index] = double(f);

		// compute jacobian
		Eigen::VectorXd local_gradient = autodiff::gradient(f, related_parameters);
		int from_vertex1_parameter_id = VertexIdToParameterId(from_vertex_handle1.idx());
		int to_vertex1_parameter_id = VertexIdToParameterId(to_vertex_handle1.idx());
		int edge1_paramter_id = EdgeIdToParameterId(edge1_id);
		int from_vertex2_parameter_id = VertexIdToParameterId(from_vertex_handle2.idx());
		int to_vertex2_parameter_id = VertexIdToParameterId(to_vertex_handle2.idx());
		int edge2_paramter_id = EdgeIdToParameterId(edge2_id);
		_jacobian(constraint_index, from_vertex1_parameter_id) += local_gradient[0];
		_jacobian(constraint_index, from_vertex1_parameter_id + 1) += local_gradient[1];
		_jacobian(constraint_index, from_vertex1_parameter_id + 2) += local_gradient[2];
		_jacobian(constraint_index, to_vertex1_parameter_id) += local_gradient[3];
		_jacobian(constraint_index, to_vertex1_parameter_id + 1) += local_gradient[4];
		_jacobian(constraint_index, to_vertex1_parameter_id + 2) += local_gradient[5];
		_jacobian(constraint_index, edge1_paramter_id) += local_gradient[6];
		_jacobian(constraint_index, edge1_paramter_id + 1) += local_gradient[7];
		_jacobian(constraint_index, edge1_paramter_id + 2) += local_gradient[8];
		_jacobian(constraint_index, from_vertex2_parameter_id) += local_gradient[9];
		_jacobian(constraint_index, from_vertex2_parameter_id + 1) += local_gradient[10];
		_jacobian(constraint_index, from_vertex2_parameter_id + 2) += local_gradient[11];
		_jacobian(constraint_index, to_vertex2_parameter_id) += local_gradient[12];
		_jacobian(constraint_index, to_vertex2_parameter_id + 1) += local_gradient[13];
		_jacobian(constraint_index, to_vertex2_parameter_id + 2) += local_gradient[14];
		_jacobian(constraint_index, edge2_paramter_id) += local_gradient[15];
		_jacobian(constraint_index, edge2_paramter_id + 1) += local_gradient[16];
		_jacobian(constraint_index, edge2_paramter_id + 2) += local_gradient[17];



	}

	
}

void CoordinateDeformInfo::NoBlocking(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const
{
	// for the rest of the contact planes, they should not block the disassembly motion
	// f = edge_vector.dot(offset_direction); edge_vector is the vector of the edge, offset_direction is the offset direction of the edge
	const OpenPolyMesh* base_mesh = base_surface_.GetBaseSurface();
	int num_constraint = non_key_edge_ids_.size();
	_f.setZero(num_constraint);
	_jacobian.setZero(num_constraint, parameter_num_);
	for (int iEdge = 0; iEdge < non_key_edge_ids_.size(); ++iEdge)
	{
		int edge_id = non_key_edge_ids_[iEdge];
		const vector<ShellAssembly::EdgeInfo>& all_edge_info = *assembly_.GetEdgeInfo();
		int part1_id = all_edge_info[edge_id].part1_id_;
		int part2_id = all_edge_info[edge_id].part2_id_;

		OpenMesh::HalfedgeHandle halfedge1;
		GetHalfedge(edge_id, part1_id, assembly_, halfedge1);
		const OpenMesh::VertexHandle from_vertex_handle = base_mesh->from_vertex_handle(halfedge1);
		const OpenMesh::VertexHandle to_vertex_handle = base_mesh->to_vertex_handle(halfedge1);
		const auto& from_vertex = base_mesh->point(from_vertex_handle);
		const auto& to_vertex = base_mesh->point(to_vertex_handle);
		const auto& offset_direction = base_surface_.GetOffsetDirections()->at(edge_id);
		autodiff::ArrayXvar related_parameters(9);
		related_parameters <<
			from_vertex[0], from_vertex[1], from_vertex[2],
			to_vertex[0], to_vertex[1], to_vertex[2],
			offset_direction[0], offset_direction[1], offset_direction[2];
		autodiff::Vector3var edge_vector;
		edge_vector <<
			related_parameters[3] - related_parameters[0],
			related_parameters[4] - related_parameters[1],
			related_parameters[5] - related_parameters[2];
		edge_vector.normalize();
		autodiff::Vector3var offset_vector;
		offset_vector <<
			related_parameters[6], related_parameters[7], related_parameters[8];
		autodiff::Vector3var contact_normal;// because halfedge belongs to part1, this normal point from part2 to part1
		contact_normal = edge_vector.cross(offset_vector);
		contact_normal.normalize();
		// relative velocity of the two key contact edges
		Eigen::Vector3d relative_velocity;
		part_graph_->GetRelativeVelocity(part2_id, part1_id, relative_velocity);
		autodiff::var normal_dot = contact_normal.dot(relative_velocity);

		int constraint_index = iEdge;
		_f[constraint_index] = -double(normal_dot);
		if (std::isnan(_f[constraint_index]) || std::isinf(_f[constraint_index]))
		{
			std::cerr << "Error: CoordinateDeformInfo::NoBlocking: f is nan or inf!" << std::endl;
		}
		// compute jacobian
		Eigen::VectorXd local_gradient = autodiff::gradient(normal_dot, related_parameters);
		int from_vertex_parameter_id = VertexIdToParameterId(from_vertex_handle.idx());
		int to_vertex_parameter_id = VertexIdToParameterId(to_vertex_handle.idx());
		int edge_paramter_id = EdgeIdToParameterId(edge_id);
		_jacobian(constraint_index, from_vertex_parameter_id) += -local_gradient[0];
		_jacobian(constraint_index, from_vertex_parameter_id + 1) += -local_gradient[1];
		_jacobian(constraint_index, from_vertex_parameter_id + 2) += -local_gradient[2];
		_jacobian(constraint_index, to_vertex_parameter_id) += -local_gradient[3];
		_jacobian(constraint_index, to_vertex_parameter_id + 1) += -local_gradient[4];
		_jacobian(constraint_index, to_vertex_parameter_id + 2) += -local_gradient[5];
		_jacobian(constraint_index, edge_paramter_id) += -local_gradient[6];
		_jacobian(constraint_index, edge_paramter_id + 1) += -local_gradient[7];
		_jacobian(constraint_index, edge_paramter_id + 2) += -local_gradient[8];

	}
}

void CoordinateDeformInfo::KeyContactNormalPerpendicularToRelativeVelocity(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const
{
	// f = n_key.dot(v_ij); v_ij is the relative velocity of the two key contact edges
	const OpenPolyMesh* base_mesh = base_surface_.GetBaseSurface();
	int num_constraint = key_contact_pairs_.size() * 2; // each pair has two constraints: one for each contact line endpoint
	_f.setZero(num_constraint);
	_jacobian.setZero(num_constraint, parameter_num_);
	for (int iPair = 0; iPair < key_contact_pairs_.size(); ++iPair)
	{
		const auto& pair = key_contact_pairs_[iPair];
		int part0_id = pair[0];
		int part1_id = pair[1];
		if (key_edges_[iPair].size() != 2)
		{
			std::cout << "!!!!!!WARNING: CoordinateDeformInfo::KeyContactNormalPerpendicularToRelativeVelocity: num_constraint was computed as key_edges_[iPair].size() == 2, while in fact it is not, key_edges_[iPair].size() = " << key_edges_[iPair].size() << std::endl;
		}
		for (int iEdge = 0; iEdge < key_edges_[iPair].size(); ++iEdge)
		{
			OpenMesh::HalfedgeHandle halfedge1;
			int edge_id = key_edges_[iPair][iEdge].idx();
			GetHalfedge(edge_id, part1_id, assembly_, halfedge1);
			const OpenMesh::VertexHandle from_vertex_handle = base_mesh->from_vertex_handle(halfedge1);
			const OpenMesh::VertexHandle to_vertex_handle = base_mesh->to_vertex_handle(halfedge1);
			const auto& from_vertex = base_mesh->point(from_vertex_handle);
			const auto& to_vertex = base_mesh->point(to_vertex_handle);
			const auto& offset_direction = base_surface_.GetOffsetDirections()->at(edge_id);
			//  is the contact normal direction from part1 to part0
			autodiff::ArrayXvar related_parameters(9);
			related_parameters <<
				from_vertex[0], from_vertex[1], from_vertex[2],
				to_vertex[0], to_vertex[1], to_vertex[2],
				offset_direction[0], offset_direction[1], offset_direction[2];
			autodiff::Vector3var edge_vector;
			edge_vector <<
				related_parameters[3] - related_parameters[0],
				related_parameters[4] - related_parameters[1],
				related_parameters[5] - related_parameters[2];
			//edge_vector.normalize(); // I don't think we need to normalize it here
			autodiff::Vector3var offset_vector;
			offset_vector <<
				related_parameters[6], related_parameters[7], related_parameters[8];
			autodiff::Vector3var contact_normal;// because halfedge belongs to part1, this normal point from part0 to part1
			contact_normal = edge_vector.cross(offset_vector);
			contact_normal.normalize();
			// relative velocity of the two key contact edges
			Eigen::Vector3d relative_velocity;
			part_graph_->GetRelativeVelocity(part0_id, part1_id, relative_velocity);
			autodiff::var normal_dot = contact_normal.dot(relative_velocity);

			int constraint_index = iPair * 2 + iEdge;
			_f[constraint_index] = double(normal_dot);

			//cout << "KeyContactNormalPerpendicularToRelativeVelocity f = " << _f[constraint_index] << endl;

			// check if f is nan or inf
			if (std::isnan(_f[constraint_index]) || std::isinf(_f[constraint_index]))
			{
				std::cerr << "Error: CoordinateDeformInfo::KeyContactNormalPerpendicularToRelativeVelocity: f is nan or inf!" << std::endl;
				std::cerr << "f[" << constraint_index << "] = " << _f[constraint_index] << std::endl;
			}

			// compute jacobian
			Eigen::VectorXd local_gradient = autodiff::gradient(normal_dot, related_parameters);
			// print gradient for debug
			 //std::cout << "local_gradient: " << local_gradient.transpose() << std::endl;
			if (0) // debug gradient computation, compare with manual computation
			{
				autodiff::var normal_dot_2 = ((related_parameters[4] - related_parameters[1]) * related_parameters[8] - (related_parameters[5] - related_parameters[2]) * related_parameters[7]) * relative_velocity[0] +
					((related_parameters[5] - related_parameters[2]) * related_parameters[6] - (related_parameters[3] - related_parameters[0]) * related_parameters[8]) * relative_velocity[1] +
					((related_parameters[3] - related_parameters[0]) * related_parameters[7] - (related_parameters[4] - related_parameters[1]) * related_parameters[6]) * relative_velocity[2];
				Eigen::VectorXd local_gradient_2 = autodiff::gradient(normal_dot_2, related_parameters);

				// compare the two gradients
				if (!local_gradient.isApprox(local_gradient_2, 1e-8))
				{
					std::cerr << "Error: CoordinateDeformInfo::KeyContactNormalPerpendicularToRelativeVelocity: local_gradient and local_gradient_2 are not equal!" << std::endl;
					std::cerr << "local_gradient: " << local_gradient.transpose() << std::endl;
					std::cerr << "local_gradient_2: " << local_gradient_2.transpose() << std::endl;
				}
			
			}

			int from_vertex_parameter_id = VertexIdToParameterId(from_vertex_handle.idx());
			int to_vertex_parameter_id = VertexIdToParameterId(to_vertex_handle.idx());
			int edge_paramter_id = EdgeIdToParameterId(edge_id);
			_jacobian(constraint_index, from_vertex_parameter_id) += local_gradient[0];
			_jacobian(constraint_index, from_vertex_parameter_id + 1) += local_gradient[1];
			_jacobian(constraint_index, from_vertex_parameter_id + 2) += local_gradient[2];
			_jacobian(constraint_index, to_vertex_parameter_id) += local_gradient[3];
			_jacobian(constraint_index, to_vertex_parameter_id + 1) += local_gradient[4];
			_jacobian(constraint_index, to_vertex_parameter_id + 2) += local_gradient[5];
			_jacobian(constraint_index, edge_paramter_id) += local_gradient[6];
			_jacobian(constraint_index, edge_paramter_id + 1) += local_gradient[7];
			_jacobian(constraint_index, edge_paramter_id + 2) += local_gradient[8];

		}
	}
}

void CoordinateDeformInfo::AllTetrahedronVolume(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const
{
	double volume_epsilon = 1e-6; // smallest volume to consider as zero
	double offset_distance = 0.1;

	const OpenPolyMesh& base_mesh = *base_surface_.GetBaseSurface();
	int num_constraint = 3 * base_mesh.n_faces(); // split each block into 3 tetrahedrons
	_f.setZero(num_constraint);
	_jacobian.setZero(num_constraint, parameter_num_);

	for (auto f_it = base_mesh.faces_begin(); f_it != base_mesh.faces_end(); ++f_it)
	{
		// assume face is a triangle, we can compute the volume of the tetrahedron formed by the face and the offset vertices
		autodiff::ArrayXvar related_parameters(18);// 3 vertices * 3 parameters + 3 edges * 3 parameters
		std::map<int, int> vertex_id_to_parameter_id;
		int counter = 0;
		for (auto v_it = base_mesh.cfv_ccwiter(*f_it); v_it.is_valid(); ++v_it)
		{
			// this is wrong because it always assign first 3 elements of related_parameters to the input value
			//related_parameters <<
			//	base_mesh.point(*v_it)[0], base_mesh.point(*v_it)[1], base_mesh.point(*v_it)[2];

			// correct way
			related_parameters[counter * 3] = base_mesh.point(*v_it)[0];
			related_parameters[counter * 3 + 1] = base_mesh.point(*v_it)[1];
			related_parameters[counter * 3 + 2] = base_mesh.point(*v_it)[2];


			vertex_id_to_parameter_id[v_it->idx()] = counter * 3; // each vertex has 3 parameters
			counter++;
		}
		assert(counter == 3); // each face should have 3 vertices
		// add the offset directions of the edges
		std::map<int, int> edge_id_to_parameter_id;
		for (auto e_it = base_mesh.cfe_ccwbegin(*f_it); e_it.is_valid(); ++e_it)
		{
			int edge_id = e_it->idx();
			edge_id_to_parameter_id[edge_id] = counter * 3;
			//related_parameters <<
			//	base_surface_.GetOffsetDirections()->at(edge_id)[0],
			//	base_surface_.GetOffsetDirections()->at(edge_id)[1],
			//	base_surface_.GetOffsetDirections()->at(edge_id)[2];

			// correct way
			related_parameters[counter * 3] = base_surface_.GetOffsetDirections()->at(edge_id)[0];
			related_parameters[counter * 3 + 1] = base_surface_.GetOffsetDirections()->at(edge_id)[1];
			related_parameters[counter * 3 + 2] = base_surface_.GetOffsetDirections()->at(edge_id)[2];

			counter++;
		}
		assert(counter == 6); // each face should have 3 edges

		// print related parameters for debug
		//cout << "related_parameters: " << related_parameters.transpose() << endl;

		vector<autodiff::Vector3var> offset_vertex;
		for (auto v_it = base_mesh.cfv_ccwiter(*f_it); v_it.is_valid(); ++v_it)
		{
			// compute the intersection line of the two offset faces!!!!!!!!!! this is somehow not easy
			// get the two halfedges of the vertex that is in the face
			OpenMesh::SmartHalfedgeHandle hafledge_left;
			OpenMesh::SmartHalfedgeHandle hafledge_right;
			for (auto h_it = base_mesh.cfh_ccwbegin(*f_it); h_it != base_mesh.cfh_ccwend(*f_it); ++h_it)
			{
				if (base_mesh.to_vertex_handle(*h_it) == *v_it)
				{
					hafledge_left = *h_it;
					hafledge_right = base_mesh.next_halfedge_handle(*h_it);
					assert(base_mesh.from_vertex_handle(hafledge_right) == base_mesh.to_vertex_handle(hafledge_left));
					break;
				}
			}

			int edge_left_id = base_mesh.edge_handle(hafledge_left).idx();
			int edge_right_id = base_mesh.edge_handle(hafledge_right).idx();
			const OpenMesh::VertexHandle& left_vertex_handle = base_mesh.from_vertex_handle(hafledge_left);
			const OpenMesh::VertexHandle& middle_vertex_handle = *v_it;
			const OpenMesh::VertexHandle& right_vertex_handle = base_mesh.to_vertex_handle(hafledge_right);
			int left_vertex_parameter_id = vertex_id_to_parameter_id[left_vertex_handle.idx()];
			int middle_vertex_parameter_id = vertex_id_to_parameter_id[middle_vertex_handle.idx()];
			int right_vertex_parameter_id = vertex_id_to_parameter_id[right_vertex_handle.idx()];
			int edge_left_parameter_id = edge_id_to_parameter_id[edge_left_id];
			int edge_right_parameter_id = edge_id_to_parameter_id[edge_right_id];

			autodiff::Vector3var middle_vertex;
			middle_vertex <<
				related_parameters[middle_vertex_parameter_id],
				related_parameters[middle_vertex_parameter_id + 1],
				related_parameters[middle_vertex_parameter_id + 2];
			autodiff::Vector3var edge_vector_left;
			edge_vector_left <<
				related_parameters[middle_vertex_parameter_id] - related_parameters[left_vertex_parameter_id],
				related_parameters[middle_vertex_parameter_id + 1] - related_parameters[left_vertex_parameter_id + 1],
				related_parameters[middle_vertex_parameter_id + 2] - related_parameters[left_vertex_parameter_id + 2];
			autodiff::Vector3var edge_vector_right;
			edge_vector_right <<
				related_parameters[right_vertex_parameter_id] - related_parameters[middle_vertex_parameter_id],
				related_parameters[right_vertex_parameter_id + 1] - related_parameters[middle_vertex_parameter_id + 1],
				related_parameters[right_vertex_parameter_id + 2] - related_parameters[middle_vertex_parameter_id + 2];
			autodiff::Vector3var offset_vector_left;
			offset_vector_left <<
				related_parameters[edge_left_parameter_id],
				related_parameters[edge_left_parameter_id + 1],
				related_parameters[edge_left_parameter_id + 2];
			autodiff::Vector3var offset_vector_right;
			offset_vector_right <<
				related_parameters[edge_right_parameter_id],
				related_parameters[edge_right_parameter_id + 1],
				related_parameters[edge_right_parameter_id + 2];

			autodiff::Vector3var normal_left = edge_vector_left.cross(offset_vector_left);
			autodiff::Vector3var normal_right = edge_vector_right.cross(offset_vector_right);
			autodiff::Vector3var intersection_line = normal_right.cross(normal_left);// this order should make line pointing inward the face
			intersection_line.normalize();

			//auto x = double(intersection_line[0]);
			//auto y = double(intersection_line[1]);
			//auto z = double(intersection_line[2]);
			//OpenMesh::Vec3d intersection_line_openmesh(x, y, z);

			//if (intersection_line_openmesh.dot(base_mesh.normal(*f_it)) > 0)
			//{
			//	cout << "Error: CoordinateDeformInfo::AllTetrahedronVolume: intersection line is not pointing inward the face!" << endl;
			//}

			offset_vertex.push_back(middle_vertex + intersection_line * offset_distance);
		}

		vector<autodiff::Vector3var> top_vertex;
		for (auto v_it = base_mesh.cfv_ccwiter(*f_it); v_it.is_valid(); ++v_it)
		{
			int vertex_id = v_it->idx();
			int vertex_parameter_id = vertex_id_to_parameter_id[vertex_id];
			autodiff::Vector3var vertex_var;
			vertex_var <<
				related_parameters[vertex_parameter_id],
				related_parameters[vertex_parameter_id + 1],
				related_parameters[vertex_parameter_id + 2];

			//// print id
			//cout << "vertex_id = " << vertex_id << ", vertex_parameter_id = " << vertex_parameter_id << endl;
			//// print vertex coordinate
			//cout << "vertex_var = " << vertex_var.transpose() << endl;


			top_vertex.push_back(vertex_var);
		}

		vector<int> vertex_global_parameter_id;
		for (auto v_it = base_mesh.cfv_ccwiter(*f_it); v_it.is_valid(); ++v_it)
		{
			int vertex_id = v_it->idx();
			vertex_global_parameter_id.push_back(VertexIdToParameterId(vertex_id));
		}

		vector<int> edge_global_parameter_id;
		for (auto e_it = base_mesh.cfe_ccwbegin(*f_it); e_it.is_valid(); ++e_it)
		{
			int edge_id = e_it->idx();
			edge_global_parameter_id.push_back(EdgeIdToParameterId(edge_id));
		}

		// one block is split into 3 tetrahedrons, each tetrahedron is defined by 4 vertices
		// no need to divide 6.0 when computing the volume, because we only care the relative volume
		// tetrahedron 1: top_vertex[1], top_vertex[0], top_vertex[2], offset_vertex[1]
		vector<autodiff::var> tetrahedron_volumes(3);
		tetrahedron_volumes[0] = (top_vertex[0] - top_vertex[1]).cross(top_vertex[2] - top_vertex[1]).dot(offset_vertex[1] - top_vertex[1]);
		_f[f_it->idx() * 3] = volume_epsilon -double(tetrahedron_volumes[0]);
		// tetrahedron 2: offset_vertex[2], offset_vertex[0], offset_vertex[1], top_vertex[2]
		tetrahedron_volumes[1] = (offset_vertex[0] - offset_vertex[2]).cross(offset_vertex[1] - offset_vertex[2]).dot(top_vertex[2] - offset_vertex[2]);
		_f[f_it->idx() * 3 + 1] = volume_epsilon -double(tetrahedron_volumes[1]);
		// tetrahedron 3: top_vertex[0], offset_vertex[0], top_vertex[2], offset_vertex[1]
		tetrahedron_volumes[2] = (offset_vertex[0] - top_vertex[0]).cross(top_vertex[2] - top_vertex[0]).dot(offset_vertex[1] - top_vertex[0]);
		_f[f_it->idx() * 3 + 2] = volume_epsilon -double(tetrahedron_volumes[2]);

		//cout << "volume 1 =" << _f[f_it->idx() * 3] << "volume 2 =" << _f[f_it->idx() * 3+1] << "volume 3 =" << _f[f_it->idx() * 3+2] << endl;
		//// it is wierd that the volume == 0
		//// print intermediate results for debug
		// cout << "top_vertex[0] - top_vertex[1] = " << (top_vertex[0] - top_vertex[1]).transpose() << endl;
		// cout << "top_vertex[2] - top_vertex[1] = " << (top_vertex[2] - top_vertex[1]).transpose() << endl;
		// cout << "offset_vertex[1] - top_vertex[1] = " << (offset_vertex[1] - top_vertex[1]).transpose() << endl;
		// // cross product
		// cout << "cross product = " << (top_vertex[0] - top_vertex[1]).cross(top_vertex[2] - top_vertex[1]).transpose() << endl;
		// //dot product
		// cout << "dot product = " << (top_vertex[0] - top_vertex[1]).cross(top_vertex[2] - top_vertex[1]).dot(offset_vertex[1] - top_vertex[1]) << endl;
		//for (int iTet = 0; iTet < 3; ++iTet)
		//{
		//	if (double(tetrahedron_volumes[iTet]) < 0.0)
		//	{
		//		cout << "Error: CoordinateDeformInfo::AllTetrahedronVolume: volume is negative, which is not expected! double(tetrahedron_volumes[iTet]=" << double(tetrahedron_volumes[iTet]) << endl;
		//	}
		//}




		// compute jacobian
		for (int iTet = 0; iTet < 3; ++iTet)
		{
			Eigen::VectorXd local_gradient = autodiff::gradient(tetrahedron_volumes[iTet], related_parameters);
			_jacobian(f_it->idx() * 3 + iTet, vertex_global_parameter_id[0]) += -local_gradient[0];
			_jacobian(f_it->idx() * 3 + iTet, vertex_global_parameter_id[0] + 1) += -local_gradient[1];
			_jacobian(f_it->idx() * 3 + iTet, vertex_global_parameter_id[0] + 2) += -local_gradient[2];
			_jacobian(f_it->idx() * 3 + iTet, vertex_global_parameter_id[1]) += -local_gradient[3];
			_jacobian(f_it->idx() * 3 + iTet, vertex_global_parameter_id[1] + 1) += -local_gradient[4];
			_jacobian(f_it->idx() * 3 + iTet, vertex_global_parameter_id[1] + 2) += -local_gradient[5];
			_jacobian(f_it->idx() * 3 + iTet, vertex_global_parameter_id[2]) += -local_gradient[6];
			_jacobian(f_it->idx() * 3 + iTet, vertex_global_parameter_id[2] + 1) += -local_gradient[7];
			_jacobian(f_it->idx() * 3 + iTet, vertex_global_parameter_id[2] + 2) += -local_gradient[8];
			_jacobian(f_it->idx() * 3 + iTet, edge_global_parameter_id[0]) += -local_gradient[9];
			_jacobian(f_it->idx() * 3 + iTet, edge_global_parameter_id[0] + 1) += -local_gradient[10];
			_jacobian(f_it->idx() * 3 + iTet, edge_global_parameter_id[0] + 2) += -local_gradient[11];
			_jacobian(f_it->idx() * 3 + iTet, edge_global_parameter_id[1]) += -local_gradient[12];
			_jacobian(f_it->idx() * 3 + iTet, edge_global_parameter_id[1] + 1) += -local_gradient[13];
			_jacobian(f_it->idx() * 3 + iTet, edge_global_parameter_id[1] + 2) += -local_gradient[14];
			_jacobian(f_it->idx() * 3 + iTet, edge_global_parameter_id[2]) += -local_gradient[15];
			_jacobian(f_it->idx() * 3 + iTet, edge_global_parameter_id[2] + 1) += -local_gradient[16];
			_jacobian(f_it->idx() * 3 + iTet, edge_global_parameter_id[2] + 2) += -local_gradient[17];
		}

	}
}

double CoordinateDeformInfo::DistanceToGlobalShape(Eigen::VectorXd& _gradient) const
{
	// Discregrid example https://github.com/InteractiveComputerGraphics/Discregrid/blob/master/cmd/generate_sdf/main.cpp
	
	double f = 0.0;
	if (0)
	{
		double distance_sum = 0.0;
		_gradient.setZero(parameter_num_);
		for (int iVertex = 0; iVertex < base_vertex_num_; ++iVertex)
		{
			OpenMesh::Vec3f vertex_coord = base_surface_.GetBaseSurface()->point(OpenMesh::VertexHandle(iVertex));
			Eigen::Vector3d grad_vertex;
			double distance = distance_smooth_shape_->interpolate(
				distance_smooth_shape_id_, { vertex_coord[0], vertex_coord[1], vertex_coord[2] }, &grad_vertex);

			// check if the distance is inf
			if (std::isinf(distance) || std::isnan(distance))
			{
				std::cerr << "Error: CoordinateDeformInfo::DistanceToGlobalShape: distance is inf or nan at vertex " << iVertex << std::endl;
				continue; // skip this vertex
			}

			distance_sum += distance;
			// compute gradient
			int parameter_id = VertexIdToParameterId(iVertex);
			_gradient[parameter_id] = grad_vertex[0];
			_gradient[parameter_id + 1] = grad_vertex[1];
			_gradient[parameter_id + 2] = grad_vertex[2];
		}
		f = distance_sum;
	}
	else if (1)
	{
		double distance_max = -100000.0;
		int max_distance_vertex_id = -1;

		Eigen::Vector3d max_grad_vertex;
		for (int iVertex = 0; iVertex < base_vertex_num_; ++iVertex)
		{
			OpenMesh::Vec3f vertex_coord = base_surface_.GetBaseSurface()->point(OpenMesh::VertexHandle(iVertex));
			Eigen::Vector3d grad_vertex;
			double distance = distance_smooth_shape_->interpolate(
				distance_smooth_shape_id_, { vertex_coord[0], vertex_coord[1], vertex_coord[2] }, &grad_vertex);
			// check if the distance is inf
			if (std::isinf(distance) || std::isnan(distance))
			{
				std::cerr << "Error: CoordinateDeformInfo::DistanceToGlobalShape: distance is inf or nan at vertex " << iVertex << std::endl;
				//continue; // skip this vertex
			}
			if (distance > distance_max)
			{
				distance_max = distance;
				max_distance_vertex_id = iVertex;
				max_grad_vertex = grad_vertex; // store the gradient of the vertex with maximum distance
			}
		}

		_gradient.setZero(parameter_num_);
		int parameter_id = VertexIdToParameterId(max_distance_vertex_id);
		_gradient[parameter_id] = max_grad_vertex[0];
		_gradient[parameter_id + 1] = max_grad_vertex[1];
		_gradient[parameter_id + 2] = max_grad_vertex[2];

		f = distance_max;
	}


	return f;
}

double CoordinateDeformInfo::KeyContactSideObjectiveFunction(Eigen::VectorXd& _gradient) const
{
	// halfedge_of_part_i cross product offset_direction is contact normal direction from part_j to part_i itself.
	const OpenPolyMesh* base_mesh = base_surface_.GetBaseSurface();

	double f = 0.0;
	_gradient.setZero(parameter_num_);

	//const double epsilon = 0.001; // a small positive value to ensure the side of the key contact edge

	// f = sum max{- n_key[constraint1_greater_index_] dot penrose_tangent_, 0}
	//  +  sum max{n_key[1 - constraint1_greater_index_] dot penrose_tangent_, 0}
	for (int iPair = 0; iPair < key_contact_pairs_.size(); ++iPair)
	{
		const auto& pair = key_contact_pairs_[iPair];
		int part0_id = pair[0];
		int part1_id = pair[1];

		if (key_edges_[iPair].size() != 2)
		{
			std::cout << "!!!!!!WARNING: CoordinateDeformInfo::KeyContactSideObjectiveFunction: num_constraint was computed as key_edges_[iPair].size() == 2, while in fact it is not, key_edges_[iPair].size() = " << key_edges_[iPair].size() << std::endl;
		}

		for (int iEdge = 0; iEdge < key_edges_[iPair].size(); ++iEdge)
		{

			OpenMesh::HalfedgeHandle halfedge1;
			int edge_id = key_edges_[iPair][iEdge].idx();
			GetHalfedge(edge_id, part1_id, assembly_, halfedge1);

			const OpenMesh::VertexHandle from_vertex_handle = base_mesh->from_vertex_handle(halfedge1);
			const OpenMesh::VertexHandle to_vertex_handle = base_mesh->to_vertex_handle(halfedge1);
			const auto& from_vertex = base_mesh->point(from_vertex_handle);
			const auto& to_vertex = base_mesh->point(to_vertex_handle);
			const auto& offset_direction = base_surface_.GetOffsetDirections()->at(edge_id);

			//  is the contact normal direction from part1 to part0
			autodiff::ArrayXvar related_parameters(9);
			related_parameters <<
				from_vertex[0], from_vertex[1], from_vertex[2],
				to_vertex[0], to_vertex[1], to_vertex[2],
				offset_direction[0], offset_direction[1], offset_direction[2];
			autodiff::Vector3var edge_vector;
			edge_vector <<
				related_parameters[3] - related_parameters[0],
				related_parameters[4] - related_parameters[1],
				related_parameters[5] - related_parameters[2];
			edge_vector.normalize();
			autodiff::Vector3var offset_vector;
			offset_vector <<
				related_parameters[6], related_parameters[7], related_parameters[8];
			autodiff::Vector3var contact_normal;// because halfedge belongs to part1, this normal point from part0 to part1
			contact_normal = edge_vector.cross(offset_vector);
			contact_normal.normalize();
			autodiff::var normal_dot = contact_normal.dot(penrose_tangent_[iPair]);

			double temp = 0.0;
			if (iEdge == constraint1_greater_index_[iPair])
			{
				// n_key[constraint1_greater_index_] dot penrose_tangent_ > 0

				temp = -double(normal_dot)/* + epsilon*/;
			}
			else
			{
				// n_key[1 - constraint1_greater_index_] dot penrose_tangent_ < 0

				temp = double(normal_dot)/* + epsilon*/;
			}
			if (temp > 0.0)
			{
				f += temp;

				// compute jacobian
				Eigen::VectorXd local_gradient = autodiff::gradient(normal_dot, related_parameters);
				if (iEdge == constraint1_greater_index_[iPair])
				{
					local_gradient *= -1.0;
				}
				int from_vertex_parameter_id = VertexIdToParameterId(from_vertex_handle.idx());
				int to_vertex_parameter_id = VertexIdToParameterId(to_vertex_handle.idx());
				int edge_paramter_id = EdgeIdToParameterId(edge_id);
				_gradient(from_vertex_parameter_id) += local_gradient[0];
				_gradient(from_vertex_parameter_id + 1) += local_gradient[1];
				_gradient(from_vertex_parameter_id + 2) += local_gradient[2];
				_gradient(to_vertex_parameter_id) += local_gradient[3];
				_gradient(to_vertex_parameter_id + 1) += local_gradient[4];
				_gradient(to_vertex_parameter_id + 2) += local_gradient[5];
				_gradient(edge_paramter_id) += local_gradient[6];
				_gradient(edge_paramter_id + 1) += local_gradient[7];
				_gradient(edge_paramter_id + 2) += local_gradient[8];

			}
		}
	}
	return f;

}

double CoordinateDeformInfo::KeyContactRelationObjectiveFunction(Eigen::VectorXd& _gradient) const
{
	// for each key contact pair, the two key contact edges should have the same offset direction
	const OpenPolyMesh* base_mesh = base_surface_.GetBaseSurface();

	double f = 0.0;
	_gradient.setZero(parameter_num_);


	// f = sum max{KeyContactRelation, 0}
	for (int iPair = 0; iPair < key_contact_pairs_.size(); ++iPair)
	{
		const auto& pair = key_contact_pairs_[iPair];
		int part0_id = pair[0];
		int part1_id = pair[1];

		if (key_edges_[iPair].size() != 2)
		{
			std::cout << "!!!!!!WARNING: CoordinateDeformInfo::KeyContactRelationObjectiveFunction: num_constraint was computed as key_edges_[iPair].size() == 2, while in fact it is not, key_edges_[iPair].size() = " << key_edges_[iPair].size() << std::endl;
		}

		OpenMesh::HalfedgeHandle halfedge11;
		int edge1_id = key_edges_[iPair][constraint1_greater_index_[iPair]].idx();
		GetHalfedge(edge1_id, part1_id, assembly_, halfedge11);
		OpenMesh::HalfedgeHandle halfedge21;
		int edge2_id = key_edges_[iPair][1 - constraint1_greater_index_[iPair]].idx();
		GetHalfedge(edge2_id, part1_id, assembly_, halfedge21);

		const OpenMesh::VertexHandle from_vertex_handle1 = base_mesh->from_vertex_handle(halfedge11);
		const OpenMesh::VertexHandle to_vertex_handle1 = base_mesh->to_vertex_handle(halfedge11);
		const auto& from_vertex1 = base_mesh->point(from_vertex_handle1);
		const auto& to_vertex1 = base_mesh->point(to_vertex_handle1);
		const auto& offset_direction1 = base_surface_.GetOffsetDirections()->at(edge1_id);
		const OpenMesh::VertexHandle from_vertex_handle2 = base_mesh->from_vertex_handle(halfedge21);
		const OpenMesh::VertexHandle to_vertex_handle2 = base_mesh->to_vertex_handle(halfedge21);
		const auto& from_vertex2 = base_mesh->point(from_vertex_handle2);
		const auto& to_vertex2 = base_mesh->point(to_vertex_handle2);
		const auto& offset_direction2 = base_surface_.GetOffsetDirections()->at(edge2_id);

		//  is the contact normal direction from part1 to part0
		autodiff::ArrayXvar related_parameters(18);
		related_parameters <<
			from_vertex1[0], from_vertex1[1], from_vertex1[2],
			to_vertex1[0], to_vertex1[1], to_vertex1[2],
			offset_direction1[0], offset_direction1[1], offset_direction1[2],
			from_vertex2[0], from_vertex2[1], from_vertex2[2],
			to_vertex2[0], to_vertex2[1], to_vertex2[2],
			offset_direction2[0], offset_direction2[1], offset_direction2[2];

		autodiff::Vector3var edge_vector1;
		edge_vector1 <<
			related_parameters[3] - related_parameters[0],
			related_parameters[4] - related_parameters[1],
			related_parameters[5] - related_parameters[2];
		edge_vector1.normalize();
		autodiff::Vector3var edge_vector2;
		edge_vector2 <<
			related_parameters[12] - related_parameters[9],
			related_parameters[13] - related_parameters[10],
			related_parameters[14] - related_parameters[11];

		autodiff::Vector3var offset_vector1;
		offset_vector1 <<
			related_parameters[6], related_parameters[7], related_parameters[8];
		autodiff::Vector3var offset_vector2;
		offset_vector2 <<
			related_parameters[15], related_parameters[16], related_parameters[17];
		autodiff::Vector3var contact_normal1;// because halfedge belongs to part1, this normal point from part0 to part1
		contact_normal1 = edge_vector1.cross(offset_vector1);
		contact_normal1.normalize();
		autodiff::Vector3var contact_normal2;// because halfedge belongs to part1, this normal point from part0 to part1
		contact_normal2 = edge_vector2.cross(offset_vector2);
		contact_normal2.normalize();

		autodiff::var temp1 = contact_normal1.dot(penrose_normal_[iPair]) / contact_normal1.dot(penrose_tangent_[iPair]);
		autodiff::var temp2 = contact_normal2.dot(penrose_normal_[iPair]) / contact_normal2.dot(penrose_tangent_[iPair]);
		autodiff::var f_temp = temp2 - temp1;

		if (double(f_temp) > 0.0)
		{
			f += double(f_temp);

			// compute gradient
			Eigen::VectorXd local_gradient = autodiff::gradient(f_temp, related_parameters);
			int from_vertex1_parameter_id = VertexIdToParameterId(from_vertex_handle1.idx());
			int to_vertex1_parameter_id = VertexIdToParameterId(to_vertex_handle1.idx());
			int edge1_paramter_id = EdgeIdToParameterId(edge1_id);
			int from_vertex2_parameter_id = VertexIdToParameterId(from_vertex_handle2.idx());
			int to_vertex2_parameter_id = VertexIdToParameterId(to_vertex_handle2.idx());
			int edge2_paramter_id = EdgeIdToParameterId(edge2_id);
			_gradient(from_vertex1_parameter_id) += local_gradient[0];
			_gradient(from_vertex1_parameter_id + 1) += local_gradient[1];
			_gradient(from_vertex1_parameter_id + 2) += local_gradient[2];
			_gradient(to_vertex1_parameter_id) += local_gradient[3];
			_gradient(to_vertex1_parameter_id + 1) += local_gradient[4];
			_gradient(to_vertex1_parameter_id + 2) += local_gradient[5];
			_gradient(edge1_paramter_id) += local_gradient[6];
			_gradient(edge1_paramter_id + 1) += local_gradient[7];
			_gradient(edge1_paramter_id + 2) += local_gradient[8];
			_gradient(from_vertex2_parameter_id) += local_gradient[9];
			_gradient(from_vertex2_parameter_id + 1) += local_gradient[10];
			_gradient(from_vertex2_parameter_id + 2) += local_gradient[11];
			_gradient(to_vertex2_parameter_id) += local_gradient[12];
			_gradient(to_vertex2_parameter_id + 1) += local_gradient[13];
			_gradient(to_vertex2_parameter_id + 2) += local_gradient[14];
			_gradient(edge2_paramter_id) += local_gradient[15];
			_gradient(edge2_paramter_id + 1) += local_gradient[16];
			_gradient(edge2_paramter_id + 2) += local_gradient[17];

		}
	}
	return f;

}

//double CoordinateDeformInfo::KeyContactDirectionObjectiveFunction(Eigen::VectorXd& _gradient) const
//{
//	// halfedge_of_part_i cross product offset_direction is contact normal direction from part_j to part_i itself.
//	const OpenPolyMesh* base_mesh = base_surface_.GetBaseSurface();
//
//	double f = 0.0;
//	_gradient.setZero(parameter_num_);
//
//	// f = sum max{-(edge.nomalize() x offset_direction) * penrose_normal, 0}
//	for (int iPair = 0; iPair < key_contact_pairs_.size(); ++iPair)
//	{
//		const auto& pair = key_contact_pairs_[iPair];
//		int part0_id = pair[0];
//		int part1_id = pair[1];
//
//		for (int iEdge = 0; iEdge < key_edges_[iPair].size(); ++iEdge)
//		{
//			OpenMesh::HalfedgeHandle halfedge1;
//			int edge_id = key_edges_[iPair][iEdge].idx();
//			GetHalfedge(edge_id, part1_id, assembly_, halfedge1);
//
//			const OpenMesh::VertexHandle from_vertex_handle = base_mesh->from_vertex_handle(halfedge1);
//			const OpenMesh::VertexHandle to_vertex_handle = base_mesh->to_vertex_handle(halfedge1);
//			const auto& from_vertex = base_mesh->point(from_vertex_handle);
//			const auto& to_vertex = base_mesh->point(to_vertex_handle);
//			const auto& offset_direction = base_surface_.GetOffsetDirections()->at(edge_id);
//
//			//  is the contact normal direction from part1 to part0
//			autodiff::ArrayXvar related_parameters(9);
//			related_parameters <<
//				from_vertex[0], from_vertex[1], from_vertex[2],
//				to_vertex[0], to_vertex[1], to_vertex[2],
//				offset_direction[0], offset_direction[1], offset_direction[2];
//			autodiff::Vector3var edge_vector;
//			edge_vector <<
//				related_parameters[3] - related_parameters[0],
//				related_parameters[4] - related_parameters[1],
//				related_parameters[5] - related_parameters[2];
//			//edge_vector.normalize();
//			autodiff::Vector3var offset_vector;
//			offset_vector <<
//				related_parameters[6], related_parameters[7], related_parameters[8];
//			autodiff::Vector3var contact_normal;// because halfedge belongs to part1, this normal point from part0 to part1
//			contact_normal = edge_vector.cross(offset_vector);
//			contact_normal.normalize();
//			autodiff::var normal_dot = contact_normal.dot(penrose_normal_[iPair]);
//
//			if (-double(normal_dot) > 0.0)
//			{
//				f += -double(normal_dot);
//
//				// check if f is nan or inf
//				if (std::isnan(f) || std::isinf(f))
//				{
//					std::cerr << "Error: CoordinateDeformInfo::KeyContactDirectionObjectiveFunction: f is nan or inf!" << std::endl;
//					std::cerr << "f = " << f << std::endl;
//				}
//
//				Eigen::VectorXd local_gradient = autodiff::gradient(normal_dot, related_parameters);
//				int from_vertex_parameter_id = VertexIdToParameterId(from_vertex_handle.idx());
//				int to_vertex_parameter_id = VertexIdToParameterId(to_vertex_handle.idx());
//				int edge_paramter_id = EdgeIdToParameterId(edge_id);
//				_gradient(from_vertex_parameter_id) += -local_gradient[0];
//				_gradient(from_vertex_parameter_id + 1) += -local_gradient[1];
//				_gradient(from_vertex_parameter_id + 2) += -local_gradient[2];
//				_gradient(to_vertex_parameter_id) += -local_gradient[3];
//				_gradient(to_vertex_parameter_id + 1) += -local_gradient[4];
//				_gradient(to_vertex_parameter_id + 2) += -local_gradient[5];
//				_gradient(edge_paramter_id) += -local_gradient[6];
//				_gradient(edge_paramter_id + 1) += -local_gradient[7];
//				_gradient(edge_paramter_id + 2) += -local_gradient[8];
//			}
//		}
//	}
//
//	//cout << "KeyContactDirectionObjectiveFunction f = " << f << endl;
//	return f;
//}

void CoordinateDeformInfo::OffsetVertexInsideGlobalShape(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const
{
	double smallest_offset = 0.0005; // smallest offset inward from the surface
	double offset_distance = 0.1;

	const OpenPolyMesh& base_mesh = *base_surface_.GetBaseSurface();
	int num_constraint = GetOffsetVertexInsideGlobalShapeNum();
	_f.setZero(num_constraint);
	_jacobian.setZero(num_constraint, parameter_num_);

    // Ensure that the lambda function returns the correct type
    std::function<autodiff::VectorXreal(const autodiff::VectorXreal&)> offset_vertex_function = [&](const autodiff::VectorXreal& _x) -> autodiff::VectorXreal {
		// _x << left_vertex, middle_vertex, right_vertex, offset_vector_left, offset_vector_right;
		autodiff::Vector3real left_vertex, middle_vertex, right_vertex, offset_vector_left, offset_vector_right;
		// Extract the parameters from _x
		left_vertex << _x[0], _x[1], _x[2];
		middle_vertex << _x[3], _x[4], _x[5];
		right_vertex << _x[6], _x[7], _x[8];
		offset_vector_left << _x[9], _x[10], _x[11];
		offset_vector_right << _x[12], _x[13], _x[14];

		autodiff::Vector3real edge_vector_left;
		edge_vector_left <<
			middle_vertex[0] - left_vertex[0],
			middle_vertex[1] - left_vertex[1],
			middle_vertex[2] - left_vertex[2];
		autodiff::Vector3real edge_vector_right;
		edge_vector_right <<
			right_vertex[0] - middle_vertex[0],
			right_vertex[1] - middle_vertex[1],
			right_vertex[2] - middle_vertex[2];

		// Compute the offset vertex based on the input parameters
		autodiff::Vector3real normal_left = edge_vector_left.cross(offset_vector_left);
		//normal_left.normalize();
		autodiff::Vector3real normal_right = edge_vector_right.cross(offset_vector_right);
		//normal_right.normalize();
		autodiff::Vector3real intersection_line = normal_right.cross(normal_left);// this order should make line pointing inward the face
		intersection_line.normalize();

		autodiff::Vector3real offset_vertex =  middle_vertex + intersection_line * offset_distance;
        autodiff::VectorXreal result(3);
        result << offset_vertex[0], offset_vertex[1], offset_vertex[2]; // Populate result with offset vertex values
        return result;
    };

	for (auto f_it = base_mesh.faces_begin(); f_it != base_mesh.faces_end(); ++f_it)
	{
		int count_vertex = 0;
		for (auto v_it = base_mesh.cfv_ccwiter(*f_it); v_it.is_valid(); ++v_it)
		{
			autodiff::VectorXreal related_parameters(15);

			// compute the intersection line of the two offset faces!!!!!!!!!! this is somehow not easy
			// get the two halfedges of the vertex that is in the face
			OpenMesh::SmartHalfedgeHandle hafledge_left;
			OpenMesh::SmartHalfedgeHandle hafledge_right;
			for (auto h_it = base_mesh.cfh_ccwbegin(*f_it); h_it != base_mesh.cfh_ccwend(*f_it); ++h_it)
			{
				if (base_mesh.to_vertex_handle(*h_it) == *v_it)
				{
					hafledge_left = *h_it;
					hafledge_right = base_mesh.next_halfedge_handle(*h_it);
					assert(base_mesh.from_vertex_handle(hafledge_right) == base_mesh.to_vertex_handle(hafledge_left));
					break;
				}
			}

			int edge_left_id = base_mesh.edge_handle(hafledge_left).idx();
			int edge_right_id = base_mesh.edge_handle(hafledge_right).idx();
			const OpenMesh::VertexHandle& left_vertex_handle = base_mesh.from_vertex_handle(hafledge_left);
			const OpenMesh::VertexHandle& middle_vertex_handle = *v_it;
			const OpenMesh::VertexHandle& right_vertex_handle = base_mesh.to_vertex_handle(hafledge_right);

			related_parameters << 
				base_mesh.point(left_vertex_handle)[0], base_mesh.point(left_vertex_handle)[1], base_mesh.point(left_vertex_handle)[2],
				base_mesh.point(middle_vertex_handle)[0], base_mesh.point(middle_vertex_handle)[1], base_mesh.point(middle_vertex_handle)[2],
				base_mesh.point(right_vertex_handle)[0], base_mesh.point(right_vertex_handle)[1], base_mesh.point(right_vertex_handle)[2],
				base_surface_.GetOffsetDirections()->at(edge_left_id)[0], base_surface_.GetOffsetDirections()->at(edge_left_id)[1], base_surface_.GetOffsetDirections()->at(edge_left_id)[2],
				base_surface_.GetOffsetDirections()->at(edge_right_id)[0], base_surface_.GetOffsetDirections()->at(edge_right_id)[1], base_surface_.GetOffsetDirections()->at(edge_right_id)[2];
		


			autodiff::VectorXreal vertex_offset;                              // the output vector F = f(x) evaluated together with Jacobian matrix below
			Eigen::MatrixXd J_vertex_offset2related_parameters = autodiff::jacobian(offset_vertex_function, wrt(related_parameters), autodiff::at(related_parameters), vertex_offset);

			Eigen::Vector3d grad_sdf2vertex_offset;
			Eigen::Vector3d vertex_offset_eigen(vertex_offset[0].val(), vertex_offset[1].val(), vertex_offset[2].val());
			double sdf = sdf_coarse_shape_->interpolate(sdf_coarse_shape_id_, vertex_offset_eigen, &grad_sdf2vertex_offset);
			_f[3 * f_it->idx() + count_vertex] = sdf + smallest_offset; // sdf <= - smallest_offset means the offset vertex is inside the global shape

			// check if f is inf or nan
			if (std::isinf(sdf) || std::isnan(sdf))
			{
				std::cerr << "Error: CoordinateDeformInfo::OffsetVertexInsideGlobalShape: sdf is inf or nan at face " << f_it->idx() << ", vertex " << count_vertex << std::endl;
				//continue; // skip this vertex
			}

			Eigen::VectorXd local_gradient = grad_sdf2vertex_offset.transpose() * J_vertex_offset2related_parameters; // gradient of sdf with respect to related_parameters

			int left_vertex_parameter_id = VertexIdToParameterId(left_vertex_handle.idx());
			int middle_vertex_parameter_id = VertexIdToParameterId(middle_vertex_handle.idx());
			int right_vertex_parameter_id = VertexIdToParameterId(right_vertex_handle.idx());
			int edge_left_parameter_id = EdgeIdToParameterId(edge_left_id);
			int edge_right_parameter_id = EdgeIdToParameterId(edge_right_id);
			_jacobian(3 * f_it->idx() + count_vertex, left_vertex_parameter_id) += local_gradient[0];
			_jacobian(3 * f_it->idx() + count_vertex, left_vertex_parameter_id + 1) += local_gradient[1];
			_jacobian(3 * f_it->idx() + count_vertex, left_vertex_parameter_id + 2) += local_gradient[2];
			_jacobian(3 * f_it->idx() + count_vertex, middle_vertex_parameter_id) += local_gradient[3];
			_jacobian(3 * f_it->idx() + count_vertex, middle_vertex_parameter_id + 1) += local_gradient[4];
			_jacobian(3 * f_it->idx() + count_vertex, middle_vertex_parameter_id + 2) += local_gradient[5];
			_jacobian(3 * f_it->idx() + count_vertex, right_vertex_parameter_id) += local_gradient[6];
			_jacobian(3 * f_it->idx() + count_vertex, right_vertex_parameter_id + 1) += local_gradient[7];
			_jacobian(3 * f_it->idx() + count_vertex, right_vertex_parameter_id + 2) += local_gradient[8];
			_jacobian(3 * f_it->idx() + count_vertex, edge_left_parameter_id) += local_gradient[9];
			_jacobian(3 * f_it->idx() + count_vertex, edge_left_parameter_id + 1) += local_gradient[10];
			_jacobian(3 * f_it->idx() + count_vertex, edge_left_parameter_id + 2) += local_gradient[11];
			_jacobian(3 * f_it->idx() + count_vertex, edge_right_parameter_id) += local_gradient[12];
			_jacobian(3 * f_it->idx() + count_vertex, edge_right_parameter_id + 1) += local_gradient[13];
			_jacobian(3 * f_it->idx() + count_vertex, edge_right_parameter_id + 2) += local_gradient[14];

			//cout << "OffsetVertexInsideGlobalShape f = " << _f[3 * f_it->idx() + count_vertex] << endl;
			//cout << "local_gradient = " << local_gradient.transpose() << endl;

			count_vertex++;
		}
		assert(count_vertex == 3); // each face should have 3 vertices



	}

}

void CoordinateDeformInfo::TopVertexOutsideGlobalShape(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const
{
	double smallest_distance = 0.0005; // smallest distance outward from the surface

	const OpenPolyMesh& base_mesh = *base_surface_.GetBaseSurface();
	int num_constraint = GetTopVertexOutsideGlobalShapeNum();
	_f.setZero(num_constraint);
	_jacobian.setZero(num_constraint, parameter_num_);

	for (auto v_it = base_mesh.vertices_begin(); v_it != base_mesh.vertices_end(); ++v_it)
	{
		int vertex_id = v_it->idx();
		Eigen::Vector3d grad_sdf2vertex;
		Eigen::Vector3d vertex(base_mesh.point(*v_it)[0], base_mesh.point(*v_it)[1], base_mesh.point(*v_it)[2]);
		double sdf = sdf_coarse_shape_->interpolate(sdf_coarse_shape_id_, vertex, &grad_sdf2vertex);
		_f[vertex_id] = smallest_distance - sdf; // sdf >= smallest_distance means the top vertex is outside the global shape

		// check if f is inf or nan
		if (std::isinf(sdf) || std::isnan(sdf))
		{
			std::cerr << "Error: CoordinateDeformInfo::TopVertexOutsideGlobalShape: sdf is inf or nan at vertex " << vertex_id << std::endl;
			//continue; // skip this vertex
		}

		int vertex_parameter_id = VertexIdToParameterId(vertex_id);
		_jacobian(vertex_id, vertex_parameter_id) += -grad_sdf2vertex[0];
		_jacobian(vertex_id, vertex_parameter_id + 1) += -grad_sdf2vertex[1];
		_jacobian(vertex_id, vertex_parameter_id + 2) += -grad_sdf2vertex[2];
	}

}

void CoordinateDeformInfo::KeyContactNormalAngle(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const
{
	// f = n_key1 * n_key2 - cos_epsilon
	const OpenPolyMesh* base_mesh = base_surface_.GetBaseSurface();

	int num_constraint = GetKeyContactNormalAngleNum();
	_f.setZero(num_constraint);
	_jacobian.setZero(num_constraint, parameter_num_);

	//double cos_epsilon = cos(0.7); // 0.1 rad is about 5.73 degrees, this is the angle tolerance for contact normal
	double cos_epsilon = cos(0.3); // 0.1 rad is about 5.73 degrees, this is the angle tolerance for contact normal

	for (int iPair = 0; iPair < key_contact_pairs_.size(); ++iPair)
	{
		const auto& pair = key_contact_pairs_[iPair];
		int part0_id = pair[0];
		int part1_id = pair[1];

		if (key_edges_[iPair].size() != 2)
		{
			std::cout << "!!!!!!WARNING: CoordinateDeformInfo::KeyContactNormalAngle: num_constraint was computed as key_edges_[iPair].size() == 2, while in fact it is not, key_edges_[iPair].size() = " << key_edges_[iPair].size() << std::endl;
		}

		OpenMesh::HalfedgeHandle halfedge11;
		int edge1_id = key_edges_[iPair][0].idx();
		GetHalfedge(edge1_id, part1_id, assembly_, halfedge11);
		OpenMesh::HalfedgeHandle halfedge21;
		int edge2_id = key_edges_[iPair][1].idx();
		GetHalfedge(edge2_id, part1_id, assembly_, halfedge21);

		const OpenMesh::VertexHandle from_vertex_handle1 = base_mesh->from_vertex_handle(halfedge11);
		const OpenMesh::VertexHandle to_vertex_handle1 = base_mesh->to_vertex_handle(halfedge11);
		const auto& from_vertex1 = base_mesh->point(from_vertex_handle1);
		const auto& to_vertex1 = base_mesh->point(to_vertex_handle1);
		const auto& offset_direction1 = base_surface_.GetOffsetDirections()->at(edge1_id);
		const OpenMesh::VertexHandle from_vertex_handle2 = base_mesh->from_vertex_handle(halfedge21);
		const OpenMesh::VertexHandle to_vertex_handle2 = base_mesh->to_vertex_handle(halfedge21);
		const auto& from_vertex2 = base_mesh->point(from_vertex_handle2);
		const auto& to_vertex2 = base_mesh->point(to_vertex_handle2);
		const auto& offset_direction2 = base_surface_.GetOffsetDirections()->at(edge2_id);

		//  is the contact normal direction from part1 to part0
		autodiff::ArrayXvar related_parameters(18);
		related_parameters <<
			from_vertex1[0], from_vertex1[1], from_vertex1[2],
			to_vertex1[0], to_vertex1[1], to_vertex1[2],
			offset_direction1[0], offset_direction1[1], offset_direction1[2],
			from_vertex2[0], from_vertex2[1], from_vertex2[2],
			to_vertex2[0], to_vertex2[1], to_vertex2[2],
			offset_direction2[0], offset_direction2[1], offset_direction2[2];

		autodiff::Vector3var edge_vector1;
		edge_vector1 <<
			related_parameters[3] - related_parameters[0],
			related_parameters[4] - related_parameters[1],
			related_parameters[5] - related_parameters[2];
		edge_vector1.normalize();
		autodiff::Vector3var edge_vector2;
		edge_vector2 <<
			related_parameters[12] - related_parameters[9],
			related_parameters[13] - related_parameters[10],
			related_parameters[14] - related_parameters[11];

		autodiff::Vector3var offset_vector1;
		offset_vector1 <<
			related_parameters[6], related_parameters[7], related_parameters[8];
		autodiff::Vector3var offset_vector2;
		offset_vector2 <<
			related_parameters[15], related_parameters[16], related_parameters[17];
		autodiff::Vector3var contact_normal1;// because halfedge belongs to part1, this normal point from part0 to part1
		contact_normal1 = edge_vector1.cross(offset_vector1);
		contact_normal1.normalize();
		autodiff::Vector3var contact_normal2;// because halfedge belongs to part1, this normal point from part0 to part1
		contact_normal2 = edge_vector2.cross(offset_vector2);
		contact_normal2.normalize();
		autodiff::var normal_dot = contact_normal1.dot(contact_normal2);

		// notice that we convert sign of normal_dot to negative, becasue we want constraint as f<= 0
		int constraint_index = iPair;
		_f[constraint_index] = double(normal_dot) - cos_epsilon;

		// compute jacobian
		Eigen::VectorXd local_gradient = autodiff::gradient(normal_dot, related_parameters);
		int from_vertex1_parameter_id = VertexIdToParameterId(from_vertex_handle1.idx());
		int to_vertex1_parameter_id = VertexIdToParameterId(to_vertex_handle1.idx());
		int edge1_paramter_id = EdgeIdToParameterId(edge1_id);
		int from_vertex2_parameter_id = VertexIdToParameterId(from_vertex_handle2.idx());
		int to_vertex2_parameter_id = VertexIdToParameterId(to_vertex_handle2.idx());
		int edge2_paramter_id = EdgeIdToParameterId(edge2_id);
		_jacobian(constraint_index, from_vertex1_parameter_id) += local_gradient[0];
		_jacobian(constraint_index, from_vertex1_parameter_id + 1) += local_gradient[1];
		_jacobian(constraint_index, from_vertex1_parameter_id + 2) += local_gradient[2];
		_jacobian(constraint_index, to_vertex1_parameter_id) += local_gradient[3];
		_jacobian(constraint_index, to_vertex1_parameter_id + 1) += local_gradient[4];
		_jacobian(constraint_index, to_vertex1_parameter_id + 2) += local_gradient[5];
		_jacobian(constraint_index, edge1_paramter_id) += local_gradient[6];
		_jacobian(constraint_index, edge1_paramter_id + 1) += local_gradient[7];
		_jacobian(constraint_index, edge1_paramter_id + 2) += local_gradient[8];
		_jacobian(constraint_index, from_vertex2_parameter_id) += local_gradient[9];
		_jacobian(constraint_index, from_vertex2_parameter_id + 1) += local_gradient[10];
		_jacobian(constraint_index, from_vertex2_parameter_id + 2) += local_gradient[11];
		_jacobian(constraint_index, to_vertex2_parameter_id) += local_gradient[12];
		_jacobian(constraint_index, to_vertex2_parameter_id + 1) += local_gradient[13];
		_jacobian(constraint_index, to_vertex2_parameter_id + 2) += local_gradient[14];
		_jacobian(constraint_index, edge2_paramter_id) += local_gradient[15];
		_jacobian(constraint_index, edge2_paramter_id + 1) += local_gradient[16];
		_jacobian(constraint_index, edge2_paramter_id + 2) += local_gradient[17];


		
	}
}


void CoordinateDeformInfo::OffsetDirectionNorm(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const
{
	// f = offset_direction.norm() - 1
	int num_constraint = edge_num_;
	_f.setZero(num_constraint);
	_jacobian.setZero(num_constraint, parameter_num_);
	const auto& offset_directions = base_surface_.GetOffsetDirections();
	for (int iEdge = 0; iEdge < edge_num_; ++iEdge)
	{
		const auto& offset_direction = offset_directions->at(iEdge);
		autodiff::Vector3var offset_direction_var;
		offset_direction_var <<
			offset_direction[0],
			offset_direction[1],
			offset_direction[2];
		//offset_direction_var.normalize();
		autodiff::var norm = offset_direction_var.norm();

		int constraint_index = iEdge;
		_f[constraint_index] = double(norm) - 1.0;

		//cout << "OffsetDirectionNorm f = " << _f[constraint_index] << endl;
		// check if f is inf or nan
		if (std::isinf(_f[constraint_index]) || std::isnan(_f[constraint_index]))
		{
			std::cerr << "Error: CoordinateDeformInfo::OffsetDirectionNorm: f is inf or nan at edge " << iEdge << std::endl;
			//continue; // skip this edge
		}

		Eigen::VectorXd local_gradient = autodiff::gradient(norm, offset_direction_var);
		int parameter_id = EdgeIdToParameterId(iEdge);
		_jacobian(constraint_index, parameter_id) = local_gradient[0];
		_jacobian(constraint_index, parameter_id + 1) = local_gradient[1];
		_jacobian(constraint_index, parameter_id + 2) = local_gradient[2];
	}
}

void CoordinateDeformInfo::EdgePerpendicularToOffsetDirection(Eigen::VectorXd& _f, Eigen::MatrixXd& _jacobian) const
{
	// f = edge_vector.dot(offset_direction)
	int num_constraint = edge_num_;
	_f.setZero(num_constraint);
	_jacobian.setZero(num_constraint, parameter_num_);
	const OpenPolyMesh* base_mesh = base_surface_.GetBaseSurface();
	const auto& offset_directions = base_surface_.GetOffsetDirections();
	for (int iEdge = 0; iEdge < edge_num_; ++iEdge)
	{
		OpenMesh::HalfedgeHandle halfedge = base_mesh->halfedge_handle(base_mesh->edge_handle(iEdge), 0); // get the first halfedge of the edge
		const OpenMesh::VertexHandle from_vertex_handle = base_mesh->from_vertex_handle(halfedge);
		const OpenMesh::VertexHandle to_vertex_handle = base_mesh->to_vertex_handle(halfedge);
		const auto& from_vertex = base_mesh->point(from_vertex_handle);
		const auto& to_vertex = base_mesh->point(to_vertex_handle);
		const auto& offset_direction = offset_directions->at(iEdge);
		autodiff::ArrayXvar related_parameters(9);
		related_parameters <<
			from_vertex[0], from_vertex[1], from_vertex[2],
			to_vertex[0], to_vertex[1], to_vertex[2],
			offset_direction[0], offset_direction[1], offset_direction[2];

		autodiff::Vector3var edge_vector;
		edge_vector <<
			related_parameters[3] - related_parameters[0],
			related_parameters[4] - related_parameters[1],
			related_parameters[5] - related_parameters[2];
		autodiff::Vector3var offset_vector;
		offset_vector <<
			related_parameters[6], related_parameters[7], related_parameters[8];
		edge_vector.normalize();
		offset_vector.normalize();
		autodiff::var dot_product = edge_vector.dot(offset_vector);

		int constraint_index = iEdge;
		_f[constraint_index] = double(dot_product);

		//cout << "EdgePerpendicularToOffsetDirection f = " << _f[constraint_index] << endl;
		// check if f is inf or nan
		if (std::isinf(_f[constraint_index]) || std::isnan(_f[constraint_index]))
		{
			std::cerr << "Error: CoordinateDeformInfo::EdgePerpendicularToOffsetDirection: f is inf or nan at edge " << iEdge << std::endl;
			//continue; // skip this edge
		}

		// compute jacobian
		Eigen::VectorXd local_gradient = autodiff::gradient(dot_product, related_parameters);
		int from_vertex_parameter_id = VertexIdToParameterId(from_vertex_handle.idx());
		int to_vertex_parameter_id = VertexIdToParameterId(to_vertex_handle.idx());
		int edge_parameter_id = EdgeIdToParameterId(iEdge);

		_jacobian(constraint_index, from_vertex_parameter_id) = local_gradient[0];
		_jacobian(constraint_index, from_vertex_parameter_id + 1) = local_gradient[1];
		_jacobian(constraint_index, from_vertex_parameter_id + 2) = local_gradient[2];
		_jacobian(constraint_index, to_vertex_parameter_id) = local_gradient[3];
		_jacobian(constraint_index, to_vertex_parameter_id + 1) = local_gradient[4];
		_jacobian(constraint_index, to_vertex_parameter_id + 2) = local_gradient[5];
		_jacobian(constraint_index, edge_parameter_id) = local_gradient[6];
		_jacobian(constraint_index, edge_parameter_id + 1) = local_gradient[7];
		_jacobian(constraint_index, edge_parameter_id + 2) = local_gradient[8];
	}
}

void CoordinateDeformInfo::GetInitialX(Eigen::VectorXd& _x) const
{
	// initialize _x with the initial assembly model
	const BaseSurface& initial_base_surface = *initial_assembly_->GetBaseSurface();
	_x.setZero(parameter_num_);
	OpenMesh::PolyMesh_ArrayKernelT<>::VertexIter v_it;
	OpenMesh::PolyMesh_ArrayKernelT<>::EdgeIter e_it;
	// set base surface vertex coordinate
	for (v_it = initial_base_surface.GetBaseSurface()->vertices_begin(); v_it != initial_base_surface.GetBaseSurface()->vertices_end(); ++v_it)
	{
		int vertex_id = v_it->idx();
		const auto& point = initial_base_surface.GetBaseSurface()->point(v_it.handle());
		_x[vertex_id * 3] = point[0];
		_x[vertex_id * 3 + 1] = point[1];
		_x[vertex_id * 3 + 2] = point[2];
	}
	// set edge offset directions
	for (e_it = initial_base_surface.GetBaseSurface()->edges_begin(); e_it != initial_base_surface.GetBaseSurface()->edges_end(); ++e_it)
	{
		int edge_id = e_it->idx();
		const auto& offset_direction = initial_base_surface.GetOffsetDirections()->at(edge_id);
		_x[base_vertex_num_ * 3 + edge_id * 3] = offset_direction[0];
		_x[base_vertex_num_ * 3 + edge_id * 3 + 1] = offset_direction[1];
		_x[base_vertex_num_ * 3 + edge_id * 3 + 2] = offset_direction[2];
	}
}

void CoordinateDeformInfo::GetHalfedge(int _edge_id, int _part_id, const ShellAssembly& _assembly, OpenMesh::HalfedgeHandle& _halfedge) const
{
	const vector<ShellAssembly::EdgeInfo>& edge_info = *_assembly.GetEdgeInfo();
	const auto& edge = edge_info[_edge_id];
	if (edge.part1_id_ == _part_id)
	{
		_halfedge = edge.halfedge1_;
	}
	else if (edge.part2_id_ == _part_id)
	{
		_halfedge = edge.halfedge2_;
	}
	else
	{
		std::cerr << "!!!!!!!!!!!!!!!Error: CoordinateDeformInfo::GetHalfedge: part_id does not match edge!" << std::endl;
	}

}

int CoordinateDeformInfo::VertexIdToParameterId(int _vertex_id) const
{
	// vertex id is the index in base surface vertex, parameter id is the index in x
	if (_vertex_id < 0 || _vertex_id >= base_vertex_num_)
	{
		std::cerr << "Error: CoordinateDeformInfo::VertexIdToParameterId: vertex_id out of range!" << std::endl;
		return -1;
	}
	return _vertex_id * 3; // each vertex has 3 parameters (x, y, z)
}

int CoordinateDeformInfo::EdgeIdToParameterId(int _edge_id) const
{
	if (_edge_id < 0 || _edge_id >= edge_num_)
	{
		std::cerr << "Error: CoordinateDeformInfo::EdgeIdToParameterId: edge_id out of range!" << std::endl;
		return -1;
	}
	return base_vertex_num_ * 3 + _edge_id * 3; // each edge has 3 parameters (offset_x, offset_y, offset_z)
}
