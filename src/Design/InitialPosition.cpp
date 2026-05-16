#include "InitialPosition.h"
#include "SurfaceContactInfo.h"
#include <Eigen/Geometry>
#include <iostream>
using std::cout;
using std::endl;
InitialPosition::InitialPosition(const OpenPolyMesh& _base_mesh, const vector<FaceCluster::ClusterInfo>& _original_face_cluster, const vector<array<int, 2>>& _key_contact_pairs, const PartGraph& _part_graph)
	: key_contact_pairs_(_key_contact_pairs)
{
	base_mesh_ = &_base_mesh;
	original_face_cluster_ = &_original_face_cluster;
	part_graph_ = &_part_graph; // the part graph of the base mesh, used to get part centers and velocities

	// code for previous version
	if (1)
	{
		pattern_.key_contact_pairs_ = _key_contact_pairs;
		pattern_.num_joints_per_pair_.resize(_key_contact_pairs.size(), 2);
		pattern_.joint_side_.resize(_key_contact_pairs.size());
		for (size_t i = 0; i < _key_contact_pairs.size(); ++i)
		{
			assert(pattern_.num_joints_per_pair_[i] == 2);
			pattern_.joint_side_[i].resize(pattern_.num_joints_per_pair_[i]);
			pattern_.joint_side_[i][0] = 0;
			pattern_.joint_side_[i][1] = 1;
		}

		InitializeContactSize();
	}
}

void InitialPosition::FindInitialContact(const vector<int>& _number_key, const vector<vector<bool>>& _key_orientation,
	double _offset_distance, double _joint_length, ContactModel& _contact_model, RenderElements* _render, bool _debug)
{
	// ratio of the total edge length to set the centers
	// leave a gap in the middle, this gap cut the contact edges into two halves
	// on one half, a joint takes joint_width_ratio of the remaining length
	const double mid_gap_ratio = 0.1;
	const double joint_width_ratio = 0.5;
	const double joint_length = _joint_length;
	//const double joint_depth = _offset_distance;

	const int k_ring = 1;

	// computed info for contact model

	//  set the info in contact_model_ later
	vector<vector<Eigen::Vector3d>> initial_contact_polyline(key_contact_pairs_.size());
	vector<vector<OpenMesh::HalfedgeHandle>> initial_contact_edges(key_contact_pairs_.size());
	vector<Eigen::Vector3d> junction_points;
	vector<vector<int>> junction_points_part_indices;
	vector<vector<int>> junction_points_contact_polyline_indices;
	vector<vector<bool>> is_start_point;
	vector<vector<double>> center_t_values(key_contact_pairs_.size());
	for (int iContact = 0; iContact < key_contact_pairs_.size(); ++iContact)
	{
		const array<int, 2>& contact_pair = key_contact_pairs_[iContact];
		int part_id1 = contact_pair[0];
		int part_id2 = contact_pair[1];
		int smaller_part_id = std::min(part_id1, part_id2);
		int larger_part_id = std::max(part_id1, part_id2);
		// this would be easier
		assert(smaller_part_id == part_id1);
		assert(larger_part_id == part_id2);

		// ====================================================================================================
		// find contact edges info for this pair
		// ====================================================================================================

		SurfaceContactInfo find_contact_edges(*base_mesh_, *original_face_cluster_);
		SurfaceContactInfo::ContactInfo contact_info;
		find_contact_edges.FindPairContactInfo(k_ring, smaller_part_id, larger_part_id, contact_info);
		vector<OpenMesh::HalfedgeHandle> contact_edges = contact_info.contact_edges;
		// make contact_edges is the halfedge of part_id1
		if (contact_edges.size() > 0)
		{
			OpenMesh::HalfedgeHandle heh = contact_edges[0];
			int face_id = base_mesh_->face_handle(heh).idx();
			// find which part this face belongs to
			int part_id = -1;
			for (int iCluster = 0; iCluster < original_face_cluster_->size(); ++iCluster)
			{
				const auto& cluster = (*original_face_cluster_)[iCluster];
				if (std::find((cluster.face_ids_[0]).begin(), (cluster.face_ids_[0]).end(), face_id) != (cluster.face_ids_[0]).end())
				{
					part_id = cluster.space_ids_[0];
					break;
				}
			}
			assert(part_id != -1);
			if (part_id != part_id1)
			{
				// need to flip the halfedge direction
				for (int iEdge = 0; iEdge < contact_edges.size(); ++iEdge)
				{
					contact_edges[iEdge] = base_mesh_->opposite_halfedge_handle(contact_edges[iEdge]);
					assert(contact_edges[iEdge].is_valid());
				}
				// also flip the stored order, so that the edges form a polyline in correct order
				std::reverse(contact_edges.begin(), contact_edges.end());
			}
		}
		else
		{
			cout << "ERROR!!!!!!!!!!!!!!!!!!!!!! InitialPosition::FindInitialContact: no contact edges found for contact pair (" << part_id1 << ", " << part_id2 << ")" << endl;
		}
		vector<Eigen::Vector3d> contact_polyline;
		// convert contact_edges to contact_polyline
		for (int iPoint = 0; iPoint < contact_edges.size(); ++iPoint)
		{
			OpenMesh::HalfedgeHandle heh = contact_edges[iPoint];
			OpenMesh::VertexHandle vh = base_mesh_->from_vertex_handle(heh);
			const auto& p = base_mesh_->point(vh);
			Eigen::Vector3d p_eig(p[0], p[1], p[2]);
			contact_polyline.push_back(p_eig);
			if (iPoint == contact_edges.size() - 1)
			{
				// add the last vertex
				OpenMesh::VertexHandle vh_to = base_mesh_->to_vertex_handle(heh);
				const auto& p_to = base_mesh_->point(vh_to);
				Eigen::Vector3d p_to_eig(p_to[0], p_to[1], p_to[2]);
				contact_polyline.push_back(p_to_eig);
			}
		}
		initial_contact_polyline[iContact] = contact_polyline;
		initial_contact_edges[iContact] = contact_edges;

		// ====================================================================================================
		// initialize center_t_values uniformly
		// ====================================================================================================

		vector<double> center_t(_number_key[iContact]);
		// uniformly in t \in (0,1), not including the two ends
		for (int iKey = 0; iKey < _number_key[iContact]; ++iKey)
		{
			center_t[iKey] = (iKey + 1.0) / (_number_key[iContact] + 1.0);
		}
		center_t_values[iContact] = center_t;

		// ====================================================================================================
		// junction points
		// ====================================================================================================
		const Eigen::Vector3d& p_start = contact_polyline[0];
		const Eigen::Vector3d& p_end = contact_polyline[contact_polyline.size() - 1];
		array<const Eigen::Vector3d*, 2> end_points = { &p_start, &p_end };
		for (int iEnd = 0; iEnd < 2; ++iEnd)
		{
			const Eigen::Vector3d& p_end = *end_points[iEnd];
			// check if this end point is close to any existing junction point
			// if not, add it to junction points, and record its part indices, and the contact polyline index
			// if yes, add its part indices to the existing junction point if not already there; also add the contact polyline index to the existing junction point
			bool found = false;
			for (int iJunction = 0; iJunction < junction_points.size(); ++iJunction)
			{
				const Eigen::Vector3d& p_junction = junction_points[iJunction];
				if ((p_end - p_junction).norm() < 1e-6)
				{
					// found a close junction point
					found = true;
					// add part indices if not already there
					if (std::find(junction_points_part_indices[iJunction].begin(), junction_points_part_indices[iJunction].end(), part_id1) == junction_points_part_indices[iJunction].end())
					{
						junction_points_part_indices[iJunction].push_back(part_id1);
					}
					if (std::find(junction_points_part_indices[iJunction].begin(), junction_points_part_indices[iJunction].end(), part_id2) == junction_points_part_indices[iJunction].end())
					{
						junction_points_part_indices[iJunction].push_back(part_id2);
					}
					// add contact polyline index if not already there
					if (std::find(junction_points_contact_polyline_indices[iJunction].begin(), junction_points_contact_polyline_indices[iJunction].end(), iContact) == junction_points_contact_polyline_indices[iJunction].end())
					{
						junction_points_contact_polyline_indices[iJunction].push_back(iContact);
						is_start_point[iJunction].push_back(iEnd == 0);
					}
					break;
				}
			}
			if (!found)
			{
				junction_points.push_back(p_end);
				junction_points_part_indices.push_back({ part_id1, part_id2 });
				junction_points_contact_polyline_indices.push_back({ iContact });
				is_start_point.push_back({ iEnd == 0 });
			}
		}

	}

	_contact_model.SetInitialModel(initial_contact_polyline, initial_contact_edges, junction_points, junction_points_part_indices,
		junction_points_contact_polyline_indices, is_start_point,
		_number_key, _key_orientation, center_t_values, _offset_distance, _joint_length, _render);
}

// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
// previous version
// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx


void InitialPosition::FindInitialContactOld(double _offset_distance, double _joint_length, RenderElements* _render, bool _debug)
{
	// ratio of the total edge length to set the centers
	// leave a gap in the middle, this gap cut the contact edges into two halves
	// on one half, a joint takes joint_width_ratio of the remaining length
	const double mid_gap_ratio = 0.1;
	const double joint_width_ratio = 0.5;
	const double joint_length = _joint_length;
	const double joint_depth = _offset_distance;

	const int k_ring = 1;

	for (int iContact = 0; iContact < pattern_.key_contact_pairs_.size(); ++iContact)
	{
		const array<int, 2>& contact_pair = pattern_.key_contact_pairs_[iContact];
		int part_id1 = contact_pair[0];
		int part_id2 = contact_pair[1];
		int smaller_part_id = std::min(part_id1, part_id2);
		int larger_part_id = std::max(part_id1, part_id2);

		// find contact edges and neighbor indo for this pair
		SurfaceContactInfo find_contact_edges(*base_mesh_, *original_face_cluster_);

		// !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
		// !!!BIG NOTE!!! in contact info, part1 is smaller_part_id and part2 is larger_part_id
		// !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

		SurfaceContactInfo::ContactInfo contact_info;
		find_contact_edges.FindPairContactInfo(k_ring, smaller_part_id, larger_part_id, contact_info);

		// now we have contact edges and k-ring neighbor info for this contact pair
		// we select center point for the joints
		int num_joints = pattern_.num_joints_per_pair_[iContact];
		int num_contact_square = 2 * num_joints;

		const vector<OpenMesh::HalfedgeHandle>& contact_edges = contact_info.contact_edges;
		// contact edges form a polyline, we first get the vertices along the polyline, then get the edge length
		vector<Eigen::Vector3d> contact_vertices;
		double full_edge_length = 0;
		for (int iEdge = 0; iEdge < contact_edges.size(); ++iEdge)
		{
			OpenMesh::HalfedgeHandle heh = contact_edges[iEdge];
			OpenMesh::VertexHandle vh1 = base_mesh_->from_vertex_handle(heh);
			OpenMesh::VertexHandle vh2 = base_mesh_->to_vertex_handle(heh);
			const auto& p1 = base_mesh_->point(vh1);
			const auto& p2 = base_mesh_->point(vh2);
			Eigen::Vector3d p1_eig(p1[0], p1[1], p1[2]);
			Eigen::Vector3d p2_eig(p2[0], p2[1], p2[2]);
			if (iEdge == 0)
			{
				contact_vertices.push_back(p1_eig);
			}
			contact_vertices.push_back(p2_eig);
			full_edge_length += (p2_eig - p1_eig).norm();
		}

		if (num_joints == 2)
		{

			vector<double> joint_positions(4);
			joint_positions[0] = (1 - mid_gap_ratio) / 2.0 * full_edge_length * (1 - joint_width_ratio); // joint 1, side 1
			joint_positions[1] = (1 - mid_gap_ratio) / 2.0 * full_edge_length;// joint 1, side 2
			joint_positions[2] = full_edge_length - joint_positions[1]; // joint 2, side 1; symmetric
			joint_positions[3] = full_edge_length - joint_positions[0]; // joint 2, side 2;  symmetric
			
			vector<Eigen::Vector3d> vertex_on_segment(4);
			vector<int> joint_on_segment(4, -1);
			for (int iJoint = 0; iJoint < num_joints; ++iJoint)
			{
				for (int iSide = 0; iSide < 2; ++iSide)
				{
					int contact_index = iJoint * 2 + iSide;
					double target_length = joint_positions[contact_index];
					FindPointOnPolyline(/* input */ target_length, contact_vertices, full_edge_length, 
						/* output */vertex_on_segment[contact_index], joint_on_segment[contact_index]);
				}
			}

			// now we need to determine ContactSquare parameters
			// center is vertex_on_segment
			// axis_x is parallel to v_rel x normal of vertex_on_segment, axis_x is oriented so that angle roughly in [-pi/2,pi/2]
			// axis_y is projection of normal of vertex_on_segment on orthogonal plane of v_rel
			// 
			for (int iJoint = 0; iJoint < num_joints; ++iJoint)
			{
				for (int iSide = 0; iSide < 2; ++iSide)
				{
					initial_contact_[iContact][iJoint][iSide].center_ = vertex_on_segment[iJoint * 2 + iSide];
				}
			}

			// find normal of each vertex_on_segment, we use the average normal of the two faces sharing the edge that the vertex is on
			vector<Eigen::Vector3d> vertex_normals(4);
			for (int iJoint = 0; iJoint < num_joints; ++iJoint)
			{
				for (int iSide = 0; iSide < 2; ++iSide)
				{
					int contact_index = iJoint * 2 + iSide;
					int seg_id = joint_on_segment[contact_index];
					assert(seg_id >= 0 && seg_id < contact_edges.size());
					OpenMesh::HalfedgeHandle heh = contact_edges[seg_id];
					OpenMesh::FaceHandle fh1 = base_mesh_->face_handle(heh);
					OpenMesh::FaceHandle fh2 = base_mesh_->opposite_face_handle(heh);
					Eigen::Vector3d normal(0, 0, 0);
					if (fh1.is_valid())
					{
						auto fn1 = base_mesh_->normal(fh1);
						Eigen::Vector3d fn1_eig(fn1[0], fn1[1], fn1[2]);
						normal += fn1_eig;
					}
					if (fh2.is_valid())
					{
						auto fn2 = base_mesh_->normal(fh2);
						Eigen::Vector3d fn2_eig(fn2[0], fn2[1], fn2[2]);
						normal += fn2_eig;
					}
					normal.normalize();
					vertex_normals[contact_index] = normal;
				}
			}

			// axix_x, axis_y, angle
			for (int iJoint = 0; iJoint < num_joints; ++iJoint)
			{
				// v_rel
				Eigen::Vector3d v_rel(0, 0, 0);
				part_graph_->GetRelativeVelocity(part_id1, part_id2, v_rel);// from part1 to part2

				for (int iSide = 0; iSide < 2; ++iSide)
				{
					// notice that the parameters are same for both sides of the joint here in the for loop
					initial_contact_[iContact][iJoint][iSide].relative_velocity_ = v_rel;
					initial_contact_[iContact][iJoint][iSide].angle_ = 0.0;
					initial_contact_[iContact][iJoint][iSide].part_from_ = part_id1;
					initial_contact_[iContact][iJoint][iSide].part_to_ = part_id2;
					initial_contact_[iContact][iJoint][iSide].joint_part_ = (pattern_.joint_side_[iContact][iJoint] == 0) ? part_id2 : part_id1; // the joint belongs to the other part
				
					initial_contact_[iContact][iJoint][iSide].l_up_ = joint_depth / 2.0;
					initial_contact_[iContact][iJoint][iSide].l_down_ = joint_depth;

					if (pattern_.joint_side_[iContact][iJoint] == 0)
					{
						initial_contact_[iContact][iJoint][iSide].l_forward_ = 0.0;
						initial_contact_[iContact][iJoint][iSide].l_back_ = joint_length;
					}
					else
					{
						initial_contact_[iContact][iJoint][iSide].l_forward_ = joint_length;
						initial_contact_[iContact][iJoint][iSide].l_back_ = 0.0;
					}
				}
				Eigen::Vector3d joint_expand_direction = initial_contact_[iContact][iJoint][1].center_ - initial_contact_[iContact][iJoint][0].center_;
				DetermineContactOrientation(pattern_.joint_side_[iContact][iJoint], v_rel, joint_expand_direction,
					vertex_normals[iJoint * 2 + 0], vertex_normals[iJoint * 2 + 1],
					initial_contact_[iContact][iJoint]);

				
			}

		}
	}
}

void InitialPosition::InitializeContactSize()
{
	initial_contact_.resize(pattern_.key_contact_pairs_.size());
	for (int iPair = 0; iPair < pattern_.key_contact_pairs_.size(); ++iPair)
	{
		initial_contact_[iPair].resize(pattern_.num_joints_per_pair_[iPair]);
	}
}

void InitialPosition::FindPointOnPolyline(const double& _length, const vector<Eigen::Vector3d>& _polyline, const double& _full_length, 
	Eigen::Vector3d& _out, int& _segment) const
{
	if (_polyline.size() == 0)
	{
		cout << "!!!!!!!!!!!!!WARNING!!!!!!!!!!! InitialPosition::FindPointOnPolyline: polyline is empty!" << endl;
		return;
	}

	assert(_length <= _full_length);
	double target_length = _length;
	for (int iSeg = 0; iSeg < _polyline.size() - 1; ++iSeg)
	{
		Eigen::Vector3d p1 = _polyline[iSeg];
		Eigen::Vector3d p2 = _polyline[iSeg + 1];
		double seg_length = (p2 - p1).norm();
		if (target_length <= seg_length)
		{
			// this is the segment
			double ratio = target_length / seg_length;
			_out = p1 + ratio * (p2 - p1);
			_segment = iSeg;
			return;
		}
		else
		{
			target_length -= seg_length;
		}
	}
	assert(false); // should not reach here
}

void InitialPosition::DetermineContactOrientation(int _joint_side, const Eigen::Vector3d& _v_relative, const Eigen::Vector3d& _joint_expand_direction, 
	const Eigen::Vector3d& _side0_vertex_normal, const Eigen::Vector3d& _side1_vertex_normal, array<ContactSquare, 2>& _joint) const
{
	assert(_joint_side == 0 || _joint_side == 1);

	// joint_side == 0 case is opposite of the joint_side == 1 case
	// so we only need to compute joint_side == 1 case, then flip axis_x for the other case

	Eigen::Vector3d v_rel = _v_relative;
	v_rel.normalize();
	// side 0 (this side means the two sides of one joint, notice its difference to the joint_side)
	Eigen::Vector3d axis_x_side0 = v_rel.cross(_side0_vertex_normal);
	if (axis_x_side0.norm() < 1e-5)
	{
		cout << "WARNING!!!!!!!!!!! InitialPosition::DetermineContactOrientation: v_rel is parallel to vertex normal!" << endl;
	}
	axis_x_side0.normalize();
	Eigen::Vector3d axis_y_side0 = _side0_vertex_normal - _side0_vertex_normal.dot(v_rel) * v_rel;
	axis_y_side0.normalize();

	if (abs(axis_x_side0.dot(_joint_expand_direction)) < 1e-5)
	{
		cout << "WARNING!!!!!!!!!!! InitialPosition::DetermineContactOrientation: joint_expand_direction is perpendicular to axis_x!" << endl;
	}

	if (axis_x_side0.dot(_joint_expand_direction) >= 0.0)
	{
		axis_x_side0 = -axis_x_side0;
	}
	_joint[0].axis_x_ = axis_x_side0;
	_joint[0].axis_y_ = axis_y_side0;

	// side 1
	Eigen::Vector3d axis_x_side1 = v_rel.cross(_side1_vertex_normal);
	if (axis_x_side1.norm() < 1e-5)
	{
		cout << "WARNING!!!!!!!!!!! InitialPosition::DetermineContactOrientation: v_rel is parallel to vertex normal!" << endl;
	}
	axis_x_side1.normalize();
	Eigen::Vector3d axis_y_side1 = _side1_vertex_normal - _side1_vertex_normal.dot(v_rel) * v_rel;
	axis_y_side1.normalize();

	if (abs(axis_x_side1.dot(_joint_expand_direction)) < 1e-5)
	{
		cout << "WARNING!!!!!!!!!!! InitialPosition::DetermineContactOrientation: joint_expand_direction is perpendicular to axis_x!" << endl;
	}

	if (axis_x_side1.dot(_joint_expand_direction) <= 0.0)
	{
		axis_x_side1 = -axis_x_side1;
	}

	_joint[1].axis_x_ = axis_x_side1;
	_joint[1].axis_y_ = axis_y_side1;

	if (_joint_side == 0)
	{
		// flip axis_x
		_joint[0].axis_x_ = -_joint[0].axis_x_;
		_joint[1].axis_x_ = -_joint[1].axis_x_;
	}
}
