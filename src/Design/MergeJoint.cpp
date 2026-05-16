#include "MergeJoint.h"
// Boost for property maps
#include <boost/property_map/property_map.hpp>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Surface_mesh.h>
// CGAL Polygon Mesh Processing
#include <CGAL/Polygon_mesh_processing/connected_components.h>
//#include <Eigen/Core>
#include <Eigen/Dense>

//#include <CGAL/Polygon_mesh_processing/keep_connected_components.h>
//#include <CGAL/Polygon_mesh_processing/keep_largest_connected_components.h>



#include <igl/per_vertex_normals.h>
#include <set>
#include <algorithm>

#include "Utility/HelpFunc.h"
#include "Mesh/MeshBoolean.h"


namespace PMP = CGAL::Polygon_mesh_processing;
typedef CGAL::Simple_cartesian<double> Kernel;
typedef CGAL::Surface_mesh<Kernel::Point_3> SurfaceMesh;

using std::vector;
using std::array;
using std::cout;
using std::endl;


MergeJoint::MergeJoint(const vector<vector<array<ContactSquare, 2>>>* _contacts, const BaseSurface* base_surface, const ShellAssembly* shell_assembly,
	const vector<OpenPolyMesh>* _initial_parts, double _CSG_tolerance)
{
	contacts_ = _contacts;
	base_surface_ = base_surface;
	shell_assembly_ = shell_assembly; 
	initial_parts_ = _initial_parts;
	CSG_tolerance_ = _CSG_tolerance;
	//triangular_initial_parts_.resize(initial_parts_->size());
	//for (int iPart = 0; iPart < initial_parts_->size(); ++iPart)
	//{
	//	triangular_initial_parts_[iPart] = (*initial_parts_)[iPart];
	//	triangular_initial_parts_[iPart].triangulate();
	//}


	//// intersector for base surface
	//const OpenPolyMesh& base_mesh = *base_surface_->GetBaseSurface();
	//Eigen::MatrixXd ver_base_mesh;
	//Eigen::MatrixXi face_base_mesh;
	//PolyMesh2Matrix(base_mesh, ver_base_mesh, face_base_mesh);
	//base_surface_intersector_.init(ver_base_mesh.cast<float>(), face_base_mesh, true);

	//// AABB for initial part top surfaces
	//shell_assembly_->ComputePartTopSurface(initial_part_top_surfaces_);
	//initial_top_surfaces_tree_.resize(initial_part_top_surfaces_.size());
 //   for (int iPart = 0; iPart < initial_part_top_surfaces_.size(); ++iPart)
 //   {
 //       Eigen::MatrixXd ver_top;
 //       Eigen::MatrixXi face_top;
 //       PolyMesh2Matrix(initial_part_top_surfaces_[iPart], ver_top, face_top);
 //       initial_top_surfaces_tree_[iPart].init(ver_top, face_top);
	//}

}

MergeJoint::~MergeJoint()
{
}

void MergeJoint::Merge(RenderElements* _render, bool _log_info)
{
	vector<vector<OpenPolyMesh>> joint_geometries;
	BuildJointGeometry(*contacts_, joint_geometries, _render, _log_info);


	// initialize merged_parts_geometry_ with initial parts
	merged_parts_geometry_.resize(initial_parts_->size());
	for (int iPart = 0; iPart < initial_parts_->size(); ++iPart)
	{
		merged_parts_geometry_[iPart] = (*initial_parts_)[iPart];
	}

	// merge the joint geometries with the shell assembly
	int count = 0;
	for (int iPair = 0; iPair < joint_geometries.size(); ++iPair)
	{
		if (count == 2)
		{
			//return;//debug by early stop
		}

		const vector<OpenPolyMesh>& joint_pair = joint_geometries[iPair];
		for (int iJoint = 0; iJoint < joint_pair.size(); ++iJoint)
		{

			assert((*contacts_)[iPair][iJoint][0].joint_part_ == (*contacts_)[iPair][iJoint][1].joint_part_);

			const OpenPolyMesh& joint_geometry = joint_pair[iJoint];
			int part_belong = (*contacts_)[iPair][iJoint][0].joint_part_;
			int part_exclude = (*contacts_)[iPair][iJoint][0].part_from_ == part_belong ? (*contacts_)[iPair][iJoint][0].part_to_ : (*contacts_)[iPair][iJoint][0].part_from_;
			
			Eigen::MatrixXd ver_joint;
			Eigen::MatrixXi face_joint;
			PolyMesh2Matrix(joint_geometry, ver_joint, face_joint);
			Eigen::MatrixXd ver_part_belong;
			Eigen::MatrixXi face_part_belong;
			PolyMesh2Matrix(merged_parts_geometry_[part_belong], ver_part_belong, face_part_belong);
			Eigen::MatrixXd ver_part_exclude;
			Eigen::MatrixXi face_part_exclude;
			PolyMesh2Matrix(merged_parts_geometry_[part_exclude], ver_part_exclude, face_part_exclude);

			// 1. intersection of joint geometry and part to exclude
			// 2. extract the connected component of the intersection that is the largest, this is the part of joint geometry that is inside the part to exclude
			// 3. part to exclude - part of joint geometry inside it
			// 4. part to belong + joint geometry


			meshhelp::MeshBoolean mesh_boolean;

			// 1.
			if (_log_info)
				cout << "step 1: intersection of joint geometry and part to exclude" << endl;
			Eigen::MatrixXd ver1_full_intersection;
			Eigen::MatrixXi face1_full_intersection;
			mesh_boolean.MeshIntersect(ver_part_exclude, face_part_exclude, ver_joint, face_joint, ver1_full_intersection, face1_full_intersection);
			OpenPolyMesh full_intersection;
			Matrix2PolyMesh(full_intersection, ver1_full_intersection, face1_full_intersection);
			vector<OpenPolyMesh> intersection_components;

			//if (iPair == 0 && iJoint == 1)
			//{
			//	part_ = merged_parts_geometry_[part_exclude];
			//	joint_ = joint_geometry;
			//	intersection_ = full_intersection;
			//}

			//2.
			// Convert Eigen mesh to CGAL mesh
			if (_log_info)
				cout << "step 2: extract the largest connected component of the intersection" << endl;
			SurfaceMesh full_intersection_cgal;
			Eigen2CgalMesh(ver1_full_intersection, face1_full_intersection, full_intersection_cgal);


			// Remove all but the largest connected component
			std::size_t num_kept = PMP::keep_largest_connected_components(full_intersection_cgal, 1);// in place operation

			// Convert cleaned CGAL mesh back to Eigen format
			Eigen::MatrixXd ver2_extracted;
			Eigen::MatrixXi face2_extracted;
			CgalMesh2Eigen(full_intersection_cgal, ver2_extracted, face2_extracted);

			// offset the extracted part of joint geometry outward along normal direction a bit, to avoid numerical issue in boolean operation
			double offset_dist = CSG_tolerance_;//1e-15
			Eigen::MatrixXd ver2_normals;
			igl::per_vertex_normals(ver2_extracted, face2_extracted, igl::PerVertexNormalsWeightingType::PER_VERTEX_NORMALS_WEIGHTING_TYPE_ANGLE, ver2_normals);
			OpenPolyMesh part_temp;
			Matrix2PolyMesh(part_temp, ver_part_exclude, face_part_exclude);
			if (!part_temp.has_face_normals())
			{
				part_temp.request_face_normals();
			}
			part_temp.update_face_normals();
			if (!part_temp.has_vertex_normals())
			{
				part_temp.request_vertex_normals();
			}
			part_temp.update_vertex_normals();
			for (int iV = 0; iV < ver2_extracted.rows(); ++iV)
			{
				// check whether normal contains NaN
				if (std::isnan(ver2_normals(iV, 0)) || std::isnan(ver2_normals(iV, 1)) || std::isnan(ver2_normals(iV, 2)))
				{
					cout << "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!Warning: NaN in normal! use OpenMesh normal instead" << endl;
					//
					OpenMesh::Vec3f onormal = part_temp.normal(part_temp.vertex_handle(iV));
					ver2_normals.row(iV)[0] = onormal[0];
					ver2_normals.row(iV)[1] = onormal[1];
					ver2_normals.row(iV)[2] = onormal[2];

				}

				ver2_extracted.row(iV) += offset_dist * ver2_normals.row(iV);
			}

			//3.
			if (_log_info)
				cout << "step 3: part to exclude - part of joint geometry inside it" << endl;
			Eigen::MatrixXd ver3_cut_joint;
			Eigen::MatrixXi face3_cut_joint;
			mesh_boolean.MeshMinus(ver_part_exclude, face_part_exclude, ver2_extracted, face2_extracted, ver3_cut_joint, face3_cut_joint);
			merged_parts_geometry_[part_exclude].clear();
			Matrix2PolyMesh(merged_parts_geometry_[part_exclude], ver3_cut_joint, face3_cut_joint);

			// if after cutting, it is disconnected, keep the largest connected component as the part geometry, and merge the rest to part_belong
			SurfaceMesh part_exclude_cgal;
			Eigen2CgalMesh(ver3_cut_joint, face3_cut_joint, part_exclude_cgal);

			// Remove all but the largest connected component
			std::size_t num_kept2 = PMP::keep_largest_connected_components(part_exclude_cgal, 1);// in place operation

			// Convert cleaned CGAL mesh back to Eigen format
			Eigen::MatrixXd ver_part_exclude_after;
			Eigen::MatrixXi face_part_exclude_after;
			CgalMesh2Eigen(part_exclude_cgal, ver_part_exclude_after, face_part_exclude_after);
			merged_parts_geometry_[part_exclude].clear();
			Matrix2PolyMesh(merged_parts_geometry_[part_exclude], ver_part_exclude_after, face_part_exclude_after);

			//// Compute connected components
			//std::vector<int> components(CGAL::num_vertices(part_exclude_cgal));
			//int ncc = PMP::connected_components(part_exclude_cgal,
			//	boost::make_iterator_property_map(components.begin(), CGAL::get(boost::vertex_index, part_exclude_cgal)));
			//if (ncc > 1)
			//{
			//	if (_log_info)
			//		std::cout << "part " << part_exclude << " is disconnected after cutting, keep the largest component and merge the rest to part " << part_belong << std::endl;

			//	// Count vertices per component
			//	std::vector<int> counts(ncc, 0);
			//	for (int i = 0; i < components.size(); ++i)
			//		counts[components[i]]++;

			//	// Identify largest component
			//	int largest_cc = std::distance(counts.begin(), std::max_element(counts.begin(), counts.end()));

			//	// Keep only the largest component in part_exclude_cgal
			//	PMP::keep_largest_connected_components(part_exclude_cgal, 1);

			//	// Convert largest component back to Eigen and update part_exclude
			//	Eigen::MatrixXd ver_part_exclude_largest;
			//	Eigen::MatrixXi face_part_exclude_largest;
			//	CgalMesh2Eigen(part_exclude_cgal, ver_part_exclude_largest, face_part_exclude_largest);
			//	merged_parts_geometry_[part_exclude].clear();
			//	Matrix2PolyMesh(merged_parts_geometry_[part_exclude], ver_part_exclude_largest, face_part_exclude_largest);

			//	// Collect IDs of non-largest components
			//	std::set<int> rest_ids;
			//	for (int i = 0; i < ncc; ++i)
			//		if (i != largest_cc)
			//			rest_ids.insert(i);

			//	// Extract rest components into a new mesh
			//	SurfaceMesh rest_components_cgal;
			//	PMP::keep_connected_components(part_exclude_cgal,
			//		boost::make_iterator_property_map(components.begin(), CGAL::get(boost::vertex_index, part_exclude_cgal)),
			//		rest_ids, rest_components_cgal);

			//	// Convert rest components to Eigen
			//	Eigen::MatrixXd ver_rest_components;
			//	Eigen::MatrixXi face_rest_components;
			//	CgalMesh2Eigen(rest_components_cgal, ver_rest_components, face_rest_components);

			//	// Merge rest components into part_belong
			//	Eigen::MatrixXd ver_part_belong_after_merge;
			//	Eigen::MatrixXi face_part_belong_after_merge;
			//	mesh_boolean.MeshUnion(ver_rest_components, face_rest_components,
			//		ver_part_belong, face_part_belong,
			//		ver_part_belong_after_merge, face_part_belong_after_merge);

			//	merged_parts_geometry_[part_belong].clear();
			//	Matrix2PolyMesh(merged_parts_geometry_[part_belong], ver_part_belong_after_merge, face_part_belong_after_merge);
			//}

			//4.
			if (_log_info)
				cout << "step 4: part to belong + joint geometry" << endl;
			Eigen::MatrixXd ver4_add_joint;
			Eigen::MatrixXi face4_add_joint;
			mesh_boolean.MeshUnion(ver2_extracted, face2_extracted, ver_part_belong, face_part_belong, ver4_add_joint, face4_add_joint);
			merged_parts_geometry_[part_belong].clear();
			Matrix2PolyMesh(merged_parts_geometry_[part_belong], ver4_add_joint, face4_add_joint);

			
		}

		count++;
	}
}

int MergeJoint::TestBuildJointGeometry(vector<vector<OpenPolyMesh>>& _joint_geometry, RenderElements* _render, bool _log_info) const
{
	return BuildJointGeometry(*contacts_, _joint_geometry, _render, _log_info);
}

int MergeJoint::BuildJointGeometry(const vector<vector<array<ContactSquare, 2>>>& _joint, vector<vector<OpenPolyMesh>>& _joint_geometry, RenderElements* _render, bool _log_info) const
{
	vector<vector<array<ContactSquare, 2>>> extended_contacts;
	bool result = ExtendContactSquares(extended_contacts, _log_info);

	if (!result)
	{
		if (_log_info)
		{
			cout << "ExtendContactSquares failed!" << endl;
		}
		return -1;
	}

	for (int iPair = 0; iPair < extended_contacts.size(); ++iPair)
	{
		const vector<array<ContactSquare, 2>>& joint_pair = extended_contacts[iPair];
		_joint_geometry.push_back(vector<OpenPolyMesh>(joint_pair.size()));
		for (int iJoint = 0; iJoint < joint_pair.size(); ++iJoint)
		{
			vector<Eigen::Vector3d> corners0, corners1;
			joint_pair[iJoint][0].GetCorners(corners0);
			joint_pair[iJoint][1].GetCorners(corners1);

			Eigen::Vector3d center0_to_1 = joint_pair[iJoint][1].center_ - joint_pair[iJoint][0].center_;
			Eigen::Vector3d center1_to_0 = -center0_to_1;

			// compute the orientation of the two squares
			Eigen::Vector3d orientation0, orientation1;
			orientation0 = (corners0[1] - corners0[0]).cross(corners0[3] - corners0[0]);
			orientation1 = (corners1[1] - corners1[0]).cross(corners1[3] - corners1[0]);

			// face normal should point outward of the joint geometry
			bool is_orientation0_good = orientation0.dot(center0_to_1) < 0.0;
			bool is_orientation1_good = orientation1.dot(center1_to_0) < 0.0;
			vector<Eigen::Vector3d> corners0_reoriented(4);// keep up points first, then down points
			vector<Eigen::Vector3d> corners1_reoriented(4);
			if (!is_orientation0_good)
			{
				corners0_reoriented = { corners0[1], corners0[0], corners0[3], corners0[2] };
			}
			else
			{
				corners0_reoriented = corners0;
			}
			if (!is_orientation1_good)
			{
				corners1_reoriented = { corners1[1], corners1[0], corners1[3], corners1[2] };
			}
			else
			{
				corners1_reoriented = corners1;
			}

			// add vertices
			OpenPolyMesh& joint_mesh = _joint_geometry[iPair][iJoint];
			vector<OpenPolyMesh::VertexHandle> v_handles0(4);
			vector<OpenPolyMesh::VertexHandle> v_handles1(4);
			for (int i = 0; i < 4; ++i)
			{
				v_handles0[i] = joint_mesh.add_vertex(OpenMesh::Vec3f(corners0_reoriented[i][0], corners0_reoriented[i][1], corners0_reoriented[i][2]));
				v_handles1[i] = joint_mesh.add_vertex(OpenMesh::Vec3f(corners1_reoriented[i][0], corners1_reoriented[i][1], corners1_reoriented[i][2]));
			}

			// add faces
			// two square faces
			joint_mesh.add_face(v_handles0[0], v_handles0[1], v_handles0[2], v_handles0[3]);
			joint_mesh.add_face(v_handles1[0], v_handles1[1], v_handles1[2], v_handles1[3]);

			// four side faces
			// 
			// up face
			joint_mesh.add_face(v_handles0[1], v_handles0[0], v_handles1[1], v_handles1[0]);
			// down face
			joint_mesh.add_face(v_handles0[3], v_handles0[2], v_handles1[3], v_handles1[2]);
			// side faces
			joint_mesh.add_face(v_handles0[1], v_handles1[0], v_handles1[3], v_handles0[2]);
			joint_mesh.add_face(v_handles1[1], v_handles0[0], v_handles0[3], v_handles1[2]);
		}
	}

	return 1;
}

bool MergeJoint::ExtendContactSquares(vector<vector<array<ContactSquare, 2>>>& _extended_contacts, bool _log_info) const
{
	_extended_contacts = *contacts_;// initialize with original contacts

	//double extend_extra = 5e-2;// to extend a bit moew
	double extend_extra = 5e-2;// to extend a bit moew

	for (int iPair = 0; iPair < contacts_->size(); ++iPair)
	{
		const vector<array<ContactSquare, 2>>& joint_pair = (*contacts_)[iPair];
		int part1 = joint_pair[0][0].part_from_;// we use the first joint's part_from and part_to as the two parts of the pair, other joints should be consistent
		int part2 = joint_pair[0][0].part_to_;
		std::vector<OpenMesh::HalfedgeHandle> contact_edges;
		shell_assembly_->ComputeContactEdges(part1, part2, contact_edges);
		std::vector<Eigen::Vector3d> contact_edges_points(contact_edges.size() + 1);
		for (int iEdge = 0; iEdge < contact_edges.size(); ++iEdge)
		{
			OpenMesh::VertexHandle vh0 = base_surface_->GetBaseSurface()->from_vertex_handle(contact_edges[iEdge]);
			auto p0 = base_surface_->GetBaseSurface()->point(vh0);
			Eigen::Vector3d p0_eig(p0[0], p0[1], p0[2]);
			contact_edges_points[iEdge] = p0_eig;
			if (iEdge == contact_edges.size() - 1)
			{
				OpenMesh::VertexHandle vh1 = base_surface_->GetBaseSurface()->to_vertex_handle(contact_edges[iEdge]);
				auto p1 = base_surface_->GetBaseSurface()->point(vh1);
				Eigen::Vector3d p1_eig(p1[0], p1[1], p1[2]);

				contact_edges_points[iEdge + 1] = p1_eig;
			}
		}

		for (int iJoint = 0; iJoint < joint_pair.size(); ++iJoint)
		{
			for (int iSide = 0; iSide < 2; ++iSide)
			{
				// intersection of the contact square plane and the contact edges polyline
				Eigen::Vector3d normal;
				joint_pair[iJoint][iSide].ComputeNormal(normal);
				vector<Eigen::Vector3d> intersection_points;
				bool is_intersect = PlanePolylineIntersection(normal, joint_pair[iJoint][iSide].center_, contact_edges_points, intersection_points);
				if (!is_intersect)
				{
					if (_log_info)
						cout << "Warning: ExtendContactSquares: no intersection between contact square plane and contact edges polyline." << endl;
					return false;
				}
				if (intersection_points.size() >= 2)
				{
					if (_log_info)
						cout << "Warning: ExtendContactSquares: less than two intersection points between contact square plane and contact edges polyline." << endl;
				}

				const Eigen::Vector3d& intersection_point = intersection_points[0];
				// project the square center to the orthogonal contact plane (normal = relative v, passing intersection point)
				Eigen::Vector3d rel_v = joint_pair[iJoint][iSide].relative_velocity_.normalized();
				Eigen::Vector3d vec_intersection_to_center = joint_pair[iJoint][iSide].center_ - intersection_point;
				// the distance from the square center to the contact edges polyline along the relative velocity direction
				// negative distance means the square center is behind the contact edges polyline
				double dist_to_plane = vec_intersection_to_center.dot(rel_v);

				if (_extended_contacts[iPair][iJoint][iSide].joint_part_ == _extended_contacts[iPair][iJoint][iSide].part_from_)
				{
					// the joint should extend to the part_from side
					// so we extend the backward length if necessary
					double dis_to_plane_back = dist_to_plane - _extended_contacts[iPair][iJoint][iSide].l_back_;
					if (dis_to_plane_back > -extend_extra) // need to extend
					{
						_extended_contacts[iPair][iJoint][iSide].l_back_ += dis_to_plane_back + extend_extra; // add a small margin
					}
				}
				else
				{
					// the joint should extend to the part_to side
					// so we extend the forward length if necessary
					double dis_to_plane_forward = dist_to_plane + _extended_contacts[iPair][iJoint][iSide].l_forward_;
					if (dis_to_plane_forward < extend_extra) // need to extend
					{
						_extended_contacts[iPair][iJoint][iSide].l_forward_ += -dis_to_plane_forward + extend_extra; // add a small margin
					}
				}
				
			}

			// extend the pair of contact squares, so that they have the same forward and backward length
			//1. we need to find out the distance between the two square centers along the relative velocity direction
			//   use center 0 as the reference, we find the coordinate of center 1
			Eigen::Vector3d rel_v = joint_pair[iJoint][0].relative_velocity_.normalized();
			Eigen::Vector3d vec_center_0_to_1 = joint_pair[iJoint][1].center_ - joint_pair[iJoint][0].center_;
			double absolute_center_1 = vec_center_0_to_1.dot(rel_v);
			//2. we extend the forward and backward lengths of both squares, so that they can cover the distance between the two centers
			double absolute_dist_forward1 = absolute_center_1 + _extended_contacts[iPair][iJoint][1].l_forward_;
			double absolute_dist_back1 = absolute_center_1 - _extended_contacts[iPair][iJoint][1].l_back_;
			double absolute_dist_forward0 = _extended_contacts[iPair][iJoint][0].l_forward_;
			double absolute_dist_back0 = -_extended_contacts[iPair][iJoint][0].l_back_;
			double max_forward = (absolute_dist_forward1 > absolute_dist_forward0) ? absolute_dist_forward1 : absolute_dist_forward0;
			double max_back = (absolute_dist_back1 < absolute_dist_back0) ? absolute_dist_back1 : absolute_dist_back0;
			
			// convert back to local coordinates
			double max_forward0 = max_forward;
			double max_back0 = -max_back;
			double max_forward1 = max_forward - absolute_center_1;
			double max_back1 = -max_back + absolute_center_1;
			_extended_contacts[iPair][iJoint][0].l_forward_ = max_forward0;
			_extended_contacts[iPair][iJoint][0].l_back_ = max_back0;
			_extended_contacts[iPair][iJoint][1].l_forward_ = max_forward1;
			_extended_contacts[iPair][iJoint][1].l_back_ = max_back1;
		}
	}

	// extend the contact squares l_up, l_down
	for (int iPair = 0; iPair < contacts_->size(); ++iPair)
	{
		const vector<array<ContactSquare, 2>>& joint_pair = (*contacts_)[iPair];
		int part1 = joint_pair[0][0].part_from_;// we use the first joint's part_from and part_to as the two parts of the pair, other joints should be consistent
		int part2 = joint_pair[0][0].part_to_;

		for (int iJoint = 0; iJoint < joint_pair.size(); ++iJoint)
		{
			// choose the vertical direction: now, we use the relative velocity cross the line(center0, cneter1)
			Eigen::Vector3d vertical_dir = joint_pair[iJoint][0].relative_velocity_.cross(joint_pair[iJoint][1].center_ - joint_pair[iJoint][0].center_).normalized();

			Eigen::Vector3d tangent0;
			joint_pair[iJoint][0].ComputeTangent(tangent0);
			Eigen::Vector3d tangent1;
			joint_pair[iJoint][1].ComputeTangent(tangent1);
			if ((vertical_dir.dot(tangent0) < 0.0 && vertical_dir.dot(tangent1) > 0.0) ||
				(vertical_dir.dot(tangent0) > 0.0 && vertical_dir.dot(tangent1) < 0.0))
			{
				if (_log_info)
				cout << "Warning: ExtendContactSquares: the two contact squares' tangent should not be opposite to each other." << endl;
				return false; // the two tangents should not be opposite to each other
			}

			// reverse the vertical direction if necessary
			if (vertical_dir.dot(tangent0) < 0.0)
			{
				vertical_dir = -vertical_dir;
			}

			// NOTICE that because line(center0, cneter1) is perpendicular to vertical_dir, so the height of center 0,1 along vertical_dir are the same
			double height_up0 = tangent0.dot(vertical_dir) * joint_pair[iJoint][0].l_up_;
			double height_down0 = tangent0.dot(vertical_dir) * joint_pair[iJoint][0].l_down_;
			double height_up1 = tangent1.dot(vertical_dir) * joint_pair[iJoint][1].l_up_;
			double height_down1 = tangent1.dot(vertical_dir) * joint_pair[iJoint][1].l_down_;
			double max_height_up = std::max(height_up0, height_up1);
			double max_height_down = std::max(height_down0, height_down1);

			max_height_up += extend_extra;
			max_height_down += extend_extra;

			double height_intersection = std::numeric_limits<double>::max();
			if (1)
			{
				// check where does the two contact plane intersect
				// plane0: normal0, passing center0
				// plane1: normal1, passing center1
				Eigen::Vector3d normal0;
				joint_pair[iJoint][0].ComputeNormal(normal0);
				Eigen::Vector3d normal1;
				joint_pair[iJoint][1].ComputeNormal(normal1);
				auto result = IntersectPlanes(normal0, joint_pair[iJoint][0].center_, normal1, joint_pair[iJoint][1].center_);
				if (result.has_value()) {
					//std::cout << "Intersection line point: " << result->first.transpose() << "\n";
					//std::cout << "Direction: " << result->second.transpose() << "\n";

					Eigen::Vector3d line_point = result->first;
					Eigen::Vector3d line_dir = result->second;// already normalized

					Eigen::Vector3d vec_center0_to_line = line_point - joint_pair[iJoint][0].center_;
					height_intersection = vec_center0_to_line.dot(vertical_dir);
				}
			}
			else
			{
				// check where does the two tangent lines intersect
				// line0: center0 + t0 * tangent0
				// line1: center1 projected + t1 * tangent1
				// project center1 along relative velocity, so that center0-center1_projected is perpendicular to relative velocity
				Eigen::Vector3d rel_v = joint_pair[iJoint][0].relative_velocity_.normalized();
				Eigen::Vector3d vec_center0_to_1 = joint_pair[iJoint][1].center_ - joint_pair[iJoint][0].center_;
				double dist_center0_to_1_along_rel_v = vec_center0_to_1.dot(rel_v);
				Eigen::Vector3d center1_projected = joint_pair[iJoint][1].center_ - dist_center0_to_1_along_rel_v * rel_v;
				// find intersection
				Eigen::Vector3d vec_center0_to_1_projected = center1_projected - joint_pair[iJoint][0].center_;
				Eigen::Matrix2d A;
				A(0, 0) = tangent0[0];
				A(0, 1) = -tangent1[0];
				A(1, 0) = tangent0[1];
				A(1, 1) = -tangent1[1];
				Eigen::Vector2d b;
				b(0) = vec_center0_to_1_projected.dot(tangent0);
				b(1) = vec_center0_to_1_projected.dot(tangent1);
				if (abs(A.determinant()) < 1e-6)
				{
					if (_log_info)
						cout << "Warning: ExtendContactSquares: the two contact squares' tangent lines are parallel." << endl;
					//return false; // the two tangent lines are parallel, should not happen
				}
				// solve by least square
				Eigen::Vector2d t = A.colPivHouseholderQr().solve(b);
				height_intersection = tangent0.dot(vertical_dir) * t[0];// the height of the intersection along vertical_dir

			}
			if (height_intersection < 0.0)
			{
				height_intersection *= -1.0;
				// do not exceed the intersection height
				if (max_height_down > height_intersection)
				{
					if (_log_info)
						cout << "Warning: ExtendContactSquares: adjust l_down to intersection height." << endl;
					max_height_down = height_intersection;
				}
			}
			else
			{
				// do not exceed the intersection height
				if (max_height_up > height_intersection)
				{
					if (_log_info)
						cout << "Warning: ExtendContactSquares: adjust l_up to intersection height." << endl;
					max_height_up = height_intersection;
				}
			}

			_extended_contacts[iPair][iJoint][0].l_up_ = max_height_up / tangent0.dot(vertical_dir);
			_extended_contacts[iPair][iJoint][0].l_down_ = max_height_down / tangent0.dot(vertical_dir);
			_extended_contacts[iPair][iJoint][1].l_up_ = max_height_up / tangent1.dot(vertical_dir);
			_extended_contacts[iPair][iJoint][1].l_down_ = max_height_down / tangent1.dot(vertical_dir);

		}
	}

	return true;

}

//int MergeJoint::BuildJointGeometry(const array<ContactSquare, 2>& _joint, OpenPolyMesh& _joint_geometry, RenderElements* _render) const
//{
//	// For Each side of the joint, find the intersection points of the forward and backward segments with the base surface
//	// If a segment does not intersect, shoot rays in both directions to find the closest intersection
//	// If any segment fails to find an intersection, return -1
//	array<Eigen::Vector3d, 4> intersection_points;
//    for (int side = 0; side < 2; ++side)
//    {
//        const ContactSquare& square = _joint[side];
//
//        // Get corners
//        vector<Eigen::Vector3d> corners;
//        square.GetCorners(corners);
//
//        // Forward segment: corners[1] to corners[2]
//        Eigen::Vector3d forward_start = corners[1];
//        Eigen::Vector3d forward_end = corners[2];
//
//        // Backward segment: corners[0] to corners[3]
//        Eigen::Vector3d back_start = corners[0];
//        Eigen::Vector3d back_end = corners[3];
//
//        // Helper to find closest intersection by shooting rays in both directions
//        auto find_closest_ray_intersection = [&](const Eigen::Vector3d& start, const Eigen::Vector3d& end) -> std::pair<bool, Eigen::Vector3d> {
//            double min_t = std::numeric_limits<double>::max();
//            Eigen::Vector3d closest_point;
//            bool found = false;
//
//            // Direction: end to start
//            Eigen::Vector3d dir1 = (start - end).normalized();
//            igl::Hit hit1;
//            bool intersect1 = base_surface_intersector_.intersectRay(
//                end.cast<float>().transpose(),
//                dir1.cast<float>().transpose(),
//                hit1
//            );
//            if (intersect1 && hit1.t < min_t) {
//                min_t = hit1.t;
//                closest_point = end + hit1.t * dir1;
//                found = true;
//            }
//
//            // Direction: start to end
//            Eigen::Vector3d dir2 = (end - start).normalized();
//            igl::Hit hit2;
//            bool intersect2 = base_surface_intersector_.intersectRay(
//                start.cast<float>().transpose(),
//                dir2.cast<float>().transpose(),
//                hit2
//            );
//            if (intersect2 && hit2.t < min_t) {
//                min_t = hit2.t;
//                closest_point = start + hit2.t * dir2;
//                found = true;
//            }
//
//            return std::make_pair(found, closest_point);
//            };
//
//        // Forward segment intersection
//        igl::Hit hit_forward;
//        bool forward_intersect = base_surface_intersector_.intersectSegment(
//            forward_start.cast<float>().transpose(),
//            (forward_end - forward_start).cast<float>().transpose(),
//            hit_forward
//        );
//		Eigen::Vector3d intersection_forward;
//        if (!forward_intersect)
//        {
//            auto result = find_closest_ray_intersection(forward_start, forward_end);  
//            if (!result.first)
//            {
//				return -1; // Failed to find intersection
//			}
//            else
//            {
//				intersection_forward = result.second;
//            }
//        }
//        else
//        {
//            intersection_forward = forward_start + hit_forward.t * (forward_end - forward_start).normalized();
//        }
//
//        // Backward segment intersection
//        igl::Hit hit_back;
//        bool back_intersect = base_surface_intersector_.intersectSegment(
//            back_start.cast<float>().transpose(),
//            (back_end - back_start).cast<float>().transpose(),
//            hit_back
//        );
//		Eigen::Vector3d intersection_back;
//        if (!back_intersect)
//        {
//            auto result = find_closest_ray_intersection(back_start, back_end);
//            if (!result.first)
//            {
//                return -1; // Failed to find intersection
//            }
//            else
//            {
//				intersection_back = result.second;
//            }
//        }
//        else
//        {
//            intersection_back = back_start + hit_back.t * (back_end - back_start).normalized();
//        }
//
//		intersection_points[side * 2] = intersection_back;
//		intersection_points[side * 2 + 1] = intersection_forward;
//    }
//    return 1;  // Success
//}