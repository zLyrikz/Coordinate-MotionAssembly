#pragma once
//#include "Modeling/BaseSurface.h"
#include "Render/RenderElements.h"
#include "Modeling/PartGraph.h"
#include <Eigen/Core>
#include <vector>
#include <array>
#include <string>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
//#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
typedef OpenMesh::PolyMesh_ArrayKernelT<>  OpenPolyMesh;
typedef CGAL::Simple_cartesian<double> Kernel;
typedef CGAL::Exact_predicates_inexact_constructions_kernel K2;
//typedef CGAL::Exact_predicates_exact_constructions_kernel K;
//typedef Kernel::Point_3 Point;
//typedef Kernel::Vector_3 Vector;
typedef CGAL::Surface_mesh<K2::Point_3> SurfaceMeshExact;
typedef CGAL::Surface_mesh<Kernel::Point_3> SurfaceMesh;
typedef boost::graph_traits<SurfaceMesh>::vertex_descriptor vertex_descriptor;
typedef boost::graph_traits<SurfaceMesh>::edge_descriptor edge_descriptor;
typedef boost::graph_traits<SurfaceMesh>::halfedge_descriptor halfedge_descriptor;
typedef boost::graph_traits<SurfaceMesh>::face_descriptor face_descriptor;
using std::vector;
using std::array;
using std::pair;
using std::string;

class ContactModel
{
public:
	struct KeyContact
	{
		// the square rotates around the relative velocity axis, passing through center
		// the two axis are perpendicular to the relative velocity axis and perpendicular to each other
		// the normal of the square is cos(angle_) * axis_x_ + sin(angle_) * axis_y_; (from part_from to part_to)
		double t_;//// parametrize the contact polyline with t in [0,1]
		double offset_up_down_;// offset along axis_y_ direction; positive is up
		Eigen::Vector3d center_;// from polyline and t value
		double angle_;

		Eigen::Vector3d axis_x_;// axis_x_ is oriented so that normal points from part_from to part_to
		Eigen::Vector3d axis_y_;
		int part_from_;// == key_contact_pair_[0]
		int part_to_;// == key_contact_pair_[1]
		Eigen::Vector3d relative_velocity_; // this is the axis of the contact square, from part_from to part_to

		// this defines the size of the square
		double l_up_; // axis_y_ direction is up
		double l_down_;
		double l_forward_; // forward is the direction of relative_velocity_
		double l_back_;	   // back is the opposite direction of relative_velocity_

		// computed values
		Eigen::Vector3d normal_;
		Eigen::Vector3d tangent_;// tangent is the up direction; perpendicular to normal and relative_velocity
		Eigen::Vector3d back_point_; // center_ - l_back_ * relative_velocity_.normalized();
		Eigen::Vector3d forward_point_; // center_ + l_forward_ * relative_velocity_.normalized();
		vector<Eigen::Vector3d> corners_; // corners of the contact square

		void UpdateSquareInfos()
		{
			ComputeNormal(normal_);
			ComputeTangent(tangent_);
			ComputeCorners(corners_, tangent_);

			back_point_ = center_ - l_back_ * relative_velocity_.normalized();
			forward_point_ = center_ + l_forward_ * relative_velocity_.normalized();
		}
		void ComputeNormal(Eigen::Vector3d& _normal) const
		{
			_normal = cos(angle_) * axis_x_ + sin(angle_) * axis_y_;
		}		
		void ComputeTangent(Eigen::Vector3d& _tangent) const
		{
			_tangent = -sin(angle_) * axis_x_ + cos(angle_) * axis_y_;
		}
		void ComputeCorners(vector<Eigen::Vector3d>& _corners, const Eigen::Vector3d& _tangent) const
		{
			// need to update tangent first
			_corners.resize(4);
			double l_up = l_up_ /*+ 0.1*/;
			double l_down = l_down_ /*- 0.1*/;
			_corners[0] = center_ + l_up * _tangent - l_back_ * relative_velocity_.normalized();
			_corners[1] = center_ + l_up * _tangent + l_forward_ * relative_velocity_.normalized();
			_corners[2] = center_ - l_down * _tangent + l_forward_ * relative_velocity_.normalized();
			_corners[3] = center_ - l_down * _tangent - l_back_ * relative_velocity_.normalized();
		}
	};
	struct ContactPolyline
	{
		// can set num_key_ == 0 so that this polyline is a simple line segment connecting start and end

		// topology relies on the polyline direction
		// we make the direction suits first part stored in key_contact_pairs_
		array<int, 2> key_contact_pair_;// the two parts forming the joint

		// topology info
		// orientation suites the polyline direction
		vector<KeyContact> key_contacts_;// key contacts for each pair;  size = key_contact_pairs_.size()
		// discrete variables
		int num_key_;// == size of key_contacts_
		// size = num_key_; true iff joint points along the relative velocity (line starts from the back to front of the key contact)
		// this decides the orientation of the key contact lines
		vector<bool> key_orientation_;

		// line: start -- key_lines_[0].first -- key_lines_[0].second -- key_lines_[1].first -- key_lines_[1].second -- ... -- end
		// number of edges = 2 * num_key_ + 1
		int start_; // junction_points_[start_] is the start point of the polyline
		Eigen::Vector3d* start_position_ = nullptr;// start position
		vector<array<Eigen::Vector3d, 2>> key_lines_;// key contact lines; size = num_key_
		int end_;// junction_points_[end_] is the end point of the polyline
		Eigen::Vector3d* end_position_ = nullptr;// end position

		// offset directions for polyline edges
		// size = number of edges = 2 * num_key_ + 1
		// first is the offset direction for start to key_lines_[0].first
		// second is the offset direction for key_lines_[0].first to key_lines_[0].second
		// ...
		// last is the offset direction for key_lines_[num_key_-1].second to end
		// key offset directions are computed from key contacts
		// supplementary offset directions are set initially and updated during optimization
		vector<Eigen::Vector3d> offset_directions_;

		// each edge offset a plane
		// from the offset direction and edge direction, we can compute the plane normal and vertex offset direction
		vector<Eigen::Vector3d> plane_normals_;// size = number of edges = 2 * num_key_ + 1; plane normal for each edge of the polyline
		vector<Eigen::Vector3d> vertex_offset_directions_;// size = number of edges + 1 = 2 *  num_key_ + 2; first and last are simply set as the first and last offset directions

		void ComputeKeyLines()
		{
			key_lines_.resize(num_key_);
			for (int iKey = 0; iKey < num_key_; iKey++)
			{
				array<Eigen::Vector3d, 2> line;
				if (key_orientation_[iKey] == true)
				{
					line[0] = key_contacts_[iKey].back_point_;
					line[1] = key_contacts_[iKey].forward_point_;
				}
				else
				{
					line[1] = key_contacts_[iKey].back_point_;
					line[0] = key_contacts_[iKey].forward_point_;
				}
				key_lines_[iKey] = line;
			}
		}
		void UpdateKeyOffsetDirection()
		{
			assert(offset_directions_.size() == 2 * num_key_ + 1);
			for (int iKey = 0; iKey < num_key_; iKey++)
			{
				Eigen::Vector3d tangent;
				key_contacts_[iKey].ComputeTangent(tangent);
				int dir_index = 2 * iKey + 1;
				offset_directions_[dir_index] = -tangent;
			}
		}
		// NOTICE that vertex_offset_directions_ for the case of num_key == 0, it is updated in UpdateContactPolylines_DefaultOffsetDirection(), NOT here
		void ComputePlaneInfos()
		{
			if (num_key_ > 0)
			{
				// plane normal for each edge
				plane_normals_.resize(2 * num_key_ + 1);
				for (int iEdge = 0; iEdge < 2 * num_key_ + 1; iEdge++)
				{
					Eigen::Vector3d edge_direction;
					if (iEdge == 0)
					{
						edge_direction = key_lines_[0][0] - *start_position_;
					}
					else if (iEdge == 2 * num_key_)
					{
						edge_direction = *end_position_ - key_lines_.back()[1];
					}
					else
					{
						int key_index = iEdge / 2;
						if (iEdge % 2 == 1)
						{
							edge_direction = key_lines_[key_index][1] - key_lines_[key_index][0];
						}
						else
						{
							edge_direction = key_lines_[key_index][0] - key_lines_[key_index - 1][1];
						}
					}
					Eigen::Vector3d plane_normal = offset_directions_[iEdge].cross(edge_direction);
					plane_normal.normalize();
					plane_normals_[iEdge] = plane_normal;
				}

				vertex_offset_directions_.resize(2 * num_key_ + 2);
				vertex_offset_directions_[0] = offset_directions_[0];
				vertex_offset_directions_.back() = offset_directions_.back();
				for (int iVertex = 1; iVertex < 2 * num_key_ + 1; iVertex++)
				{
					Eigen::Vector3d normal0 = plane_normals_[iVertex - 1];
					Eigen::Vector3d normal1 = plane_normals_[iVertex];
					Eigen::Vector3d vertex_dir = (normal0.cross(normal1)).normalized();
					vertex_offset_directions_[iVertex] = vertex_dir;

					int key_edge_index = (iVertex - 1) / 2;
					// adjust the orientation to be acute direction with the key contact offset direction
					if (vertex_offset_directions_[iVertex].dot(offset_directions_[2 * key_edge_index + 1]) < 0)
					{
						vertex_offset_directions_[iVertex] = -vertex_offset_directions_[iVertex];
					}
				}
			}
			else if (num_key_ == 0)
			{
				// plane normal for each edge
				plane_normals_.resize(1);
				Eigen::Vector3d edge_direction = *end_position_ - *start_position_;
				Eigen::Vector3d plane_normal = offset_directions_[0].cross(edge_direction);
				plane_normal.normalize();
				plane_normals_[0] = plane_normal;
			}
		}

		void SaveContactPolyline(const string& _full_file_path) const;
	};
	struct JunctionPoint
	{
		Eigen::Vector3d initial_position_;
		vector<int> part_indices_;// indices of parts that share this junction point
		vector<int> contact_polyline_indices_;// indices of contact polylines that share this junction point
		vector<bool> is_start_point_;// size = contact_polyline_indices_.size(); whether this junction point is the start point of the contact polyline
		// two orthogonal tangent directions(normalized), on the tangent plane of the base surface
		Eigen::Vector3d tangent0_;
		Eigen::Vector3d tangent1_;
		Eigen::Vector3d normal_;// normalized normal of the base surface at initial junction point

		// coordinates that determines the current position
		double u_;
		double v_;
		double w_; // offset along normal direction; positive is outward
		Eigen::Vector3d position_;// current position

		// notice that after update the position, the tangent and normal directions are not changed
		void UpdatePosition()
		{
			position_ = initial_position_ + u_ * tangent0_ + v_ * tangent1_ + w_ * normal_;
		}
	};


public:
	ContactModel();
	//ContactModel(OpenPolyMesh* _base_surface, const PartGraph* _part_graph, const vector<array<int, 2>>& _key_contact_pairs, const Eigen::Vector3d& _plane_center);
	//copy constructor and assignment operator
	ContactModel(const ContactModel& other);
	ContactModel& operator=(const ContactModel& other);
	~ContactModel() = default;

	void Initialization(const OpenPolyMesh* _base_surface, bool _is_closed, const PartGraph* _part_graph, const vector<array<int, 2>>& _key_contact_pairs, const Eigen::Vector3d& _plane_center);

	void SetInitialModel(const vector<vector<Eigen::Vector3d>>& _initial_contact_polyline, const vector<vector<OpenMesh::HalfedgeHandle>>& _initial_contact_edges,
		const vector<Eigen::Vector3d>& _initial_junction_points, const vector<vector<int>>& _junction_points_part_indices,
		const vector<vector<int>>& _junction_points_contact_polyline_indices, const vector<vector<bool>>& _is_start_point,
		const vector<int>& _number_key, const vector<vector<bool>>& _key_orientation,
		const vector<vector<double>>& _center_t, double _offset_distance, double _joint_length, RenderElements* _render = nullptr);
	//void SetUpwardOffsetMax(double _upward_offset_max);
	// NOTICE!! all the Update functions will NOT update the contact polylines; need to call UpdateContactPolylines_DefaultOffsetDirection() after all updates
	void UpdateJunctionPoint(int _junction_id, double _u, double _v, double _w);
	void UpdateKeyContactAngles(int _pair_id, int _contact_id, double _angle);
	void UpdateKeyContact(int _pair_id, int _contact_id, 
		double _t, double _offset_up_down, double _l_forward, double _l_back, double _angle);
	void UpdateContactPolylines_DefaultOffsetDirection();
	void UpdateContactPolylines();// this assumes that the offset directions are already set in each ContactPolyline

	//void Build

	// swept meshes is the solid volume that used to intersect with global mesh to get final part meshes
	bool BuildPartMeshes(vector<OpenPolyMesh>& _part_meshes, RenderElements* _render = nullptr, vector<OpenPolyMesh>* _swept_meshes = nullptr, bool _log_info = true, double _thin_edge_threshold = 0.03, double _construction_max_offset = 0.4);
	bool BuildPartMeshes_Closed(const OpenPolyMesh* _global_shape, vector<OpenPolyMesh>& _part_meshes, 
		RenderElements* _render = nullptr, vector<OpenPolyMesh>* _swept_meshes = nullptr, bool _log_info = true,
		double _crop_center_sphere = 0.0, double _thin_edge_threshold = 0.03, double _construction_max_offset = 0.4,
		const vector<Eigen::MatrixXd>* _center_decomposed_vertices = nullptr, const vector<Eigen::MatrixXi>* _center_decomposed_faces = nullptr, bool _union_center_decomposed = false,
		std::vector<std::array<OpenMesh::Vec3f, 4>>* _quads = nullptr, vector<vector<std::array<OpenMesh::Vec3f, 4>>>* _part_contacts = nullptr // _part_contacts same with _quads but separated for each part, and _quads collocts all contacts
	);

	bool BuildPartContacts(vector<SurfaceMesh>& _part_contacts, // size = contact_polyline_.size()
		RenderElements* _render = nullptr, bool _log_info = true, double _construction_max_offset = 0.4, double _thin_edge_threshold = 0.03);

	bool BuildInitialDecomposeMeshes(const OpenPolyMesh& _global_shape, vector<OpenPolyMesh>& _initial_part_meshes, RenderElements* _render = nullptr, vector<OpenPolyMesh>* _swept_meshes = nullptr, bool _log_info = true) const;
	bool BuildInitialDecomposeMeshes(const OpenPolyMesh& _global_shape, vector<Eigen::MatrixXd>& _parts_vertices, vector<Eigen::MatrixXi>& _parts_faces, RenderElements* _render = nullptr, vector<OpenPolyMesh>* _swept_meshes = nullptr, bool _log_info = true) const;

	// outer vector size = key_contact_pairs_.size()
	// inner vector size = number of key contacts for the pair; which are stored in contact_polyline_
	vector<vector<const KeyContact*>> GetKeyContacts() const;
	const vector<ContactPolyline>* GetContactPolylines() const;
	const vector<JunctionPoint>* GetJunctionPoints() const;
	bool IsClosed() const;

	// save 
	// base_surface_ to base_surface.obj
	// part_graph_ to a part_graph.txt
	// ContactPolyline vectors to multiple txts(ContactPolylineX.txt), each txt saves KeyContact vectors and polyline infos
	// JunctionPoint vectors to one AllJunctionPoints.txt
	// save the rest parameters to a txt Parameters.txt
	// all files are saved to _file_path folder: _file_path/
	void SaveContactModel(const string& _file_path) const;
	bool LoadContactModel(const string& _file_path, const OpenPolyMesh* _base_surface, const PartGraph* _part_graph);

	void Clear();

	//// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
	//// not used currently
	//bool BuildPartMeshes_Old(vector<OpenPolyMesh>& _part_meshes, RenderElements* _render = nullptr, vector<OpenPolyMesh>* _swept_meshes = nullptr, bool _log_info = true) const;
	//void BuildAllContactMeshes(vector<OpenPolyMesh>& _contact_meshes, RenderElements* _render = nullptr) const;
	//void BuildContactMesh(const ContactPolyline& _contact_polyline, OpenPolyMesh& _contact_mesh, RenderElements* _render = nullptr) const;
	//// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx


private:
	// Things should be set before calling this function:
	// contact_polyline_[i].key_contacts_[iKey].relative_velocity_
	// contact_polyline_[i].key_orientation_
	// NotEvenUpdateItself means not calling UpdateSquareInfos() in this function 
	void UpdateKeyContactCenterNAxis_NotEvenUpdateItself(int _pair_id, int _contact_id, double _t, double _offset_up_down);

	// outer vector size = part_num_ for all the output variables
	// offset each part pair contact polyline and build the part contact mesh for each part
	bool BuildPartContacts(vector<SurfaceMesh>& _part_contacts,// size = contact_polyline_.size()
		vector<vector<Eigen::Vector3d>>& _polyline_chain,
		vector<vector<Eigen::Vector3d>>& _vertex_offset_direction,
		vector<vector<double>>& _upward_offsets, vector<vector<double>>& _downward_offsets, vector<vector<bool>>& _is_upward_collapsed,
		vector<vector<bool>>& _is_downward_collapsed,
		RenderElements* _render = nullptr, bool _log_info = true, double _construction_max_offset = 0.4, double _thin_edge_threshold = 0.03);

	// output false if global self intersection occurs
	// input is_closed: whether the polyline is closed(a polygon)
	bool OffsetPolylines(const vector<Eigen::Vector3d>& _polyline, bool _is_closed, const vector<Eigen::Vector3d>& _vertex_offset_direction,
		// size = _polyline.size() - 1 if open; size = _polyline.size() if closed
		// true if edge should stay parallel to the original edge direction; false if edge can rotate freely after offsetting
		// NOTICE! this version requires no consecutive edges can be both true, otherwise it will require a global check for consistency when offsetting
		vector<bool> edge_parallel_,
		SurfaceMesh& _contact_sequence_mesh,
		// the computed offsets for each vertex along the vertex_offset_direction and opposite to it; size = _polyline.size()
		vector<double>& _upward_offsets, vector<double>& _downward_offsets,
		// the polyline edge that causes local self intersection
		// (i.e. _is_upward_collapsed[i] == true means edge:(_polyline[i],_polyline[i+1]) is shrinked to a point when offsetting opposite to the vertex_offset_direction  )
		vector<bool>& _is_upward_collapsed, vector<bool>& _is_downward_collapsed,
		vector <double> _vertex_max_offset, RenderElements* _render = nullptr, bool _test_intersection = true) const;

	// same as above but with uniform max offset for all vertices
	bool OffsetPolylines(const vector<Eigen::Vector3d>& _polyline, bool _is_closed, const vector<Eigen::Vector3d>& _vertex_offset_direction,
		vector<bool> edge_parallel_, 
		SurfaceMesh& _contact_sequence_mesh, 
		vector<double>& _upward_offsets, vector<double>& _downward_offsets,
		vector<bool>& _is_upward_collapsed, vector<bool>& _is_downward_collapsed, 	
		double _max_offset, RenderElements* _render = nullptr, bool _test_intersection = true) const;

	// same as above but without edge_parallel_ input
	bool OffsetPolylines(const vector<Eigen::Vector3d>& _polyline, bool _is_closed, const vector<Eigen::Vector3d>& _vertex_offset_direction, 
		SurfaceMesh& _contact_sequence_mesh, vector<double>& _upward_offsets, vector<double>& _downward_offsets, vector<bool>& _is_upward_collapsed,
		vector<bool>& _is_downward_collapsed,
		double _max_offset, RenderElements* _render = nullptr) const;

	void FindPointOnPolyline(const double& _t, const vector<Eigen::Vector3d>& _polyline, const double& _full_length,
		Eigen::Vector3d& _out, int& _segment) const;

	double line_line_closest_points(
		const Eigen::Vector3d& p1, const Eigen::Vector3d& u,
		const Eigen::Vector3d& p2, const Eigen::Vector3d& v,
		double eps, double& t_out, double& s_out) const;

	bool IsMeshClosed(const OpenPolyMesh& _mesh) const;

	void SaveMeshToOBJ(const OpenPolyMesh& _mesh, const string& _file_path, const string& _file_name = "base_surface") const;
	void SaveInitialPolylineFile(const string& _file_path) const;

	//// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
	//// not used currently
	//// this version may cause contact offset distance inconsistent issue
	//bool BuildPartContacts_Old(int _part_id, SurfaceMesh& _part_contacts, vector<Eigen::Vector3d>& _polyline_chain, vector<Eigen::Vector3d>& _vertex_offset_direction,
	//	vector<double>& _upward_offsets, vector<double>& _downward_offsets, vector<bool>& _is_upward_collapsed,
	//	vector<bool>& _is_downward_collapsed,
	//	RenderElements* _render = nullptr, bool _log_info = true) const;
	//// the squares that enclose the contact region for part _part_id
	//// square_ids[i] gives the square id for face i of _part_contact_squares
	//void BuildPartContactSquares(int _part_id, SurfaceMesh& _part_contact_squares, vector<SurfaceMesh>& _individual_contact_squares, vector<int>& square_ids) const;
	//// xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
private:
	// ###################################################################################################
	// NOTE!!!!!!! need to modify copy constructor and assignment operator if new data members are added
	// ALSO need to modify Clear() function
	// ###################################################################################################

	const OpenPolyMesh* base_surface_;
	bool is_closed_ = false;// is the base surface closed (like a sphere) or open (like a plane)
	const PartGraph* part_graph_ = nullptr;
	vector<array<int, 2>> all_contact_pairs_;// keep first part id < second part id; It includes all the contact pairs; by setting num_key == 0, we can avoid adding key contacts for some part pairs
	double offset_distance_ = 0.2;// the abstract contact square height
	Eigen::Vector3d plane_center_;
	double large_radius_ = 15.0;//10.0
	double small_radius_ = 0.00;
	double upward_offset_max_ =10.0;//0.005;// 

	// this is the curve that center slides on; vector index, and polyline direction same as ContactPolyline
	vector<vector<Eigen::Vector3d>> initial_contact_polyline_;
	vector<vector<OpenMesh::HalfedgeHandle>> initial_contact_edges_;// halfedge handles on the base mesh for each edge of the initial_contact_polyline_; inner vector size == initial_contact_polyline_ inner vector size - 1
	vector<double> full_lengths_;// full length of each initial_contact_polyline_

	vector<ContactPolyline> contact_polyline_;// size = key_contact_pairs_.size()
	vector<JunctionPoint> junction_points_;// junction points of several parts (referenced in ContactPolyline as the start and end point)

	vector<vector<int>> part_junction_points_;// size = part_num_; each element stores the indices of junction points that belong to the part
	vector<vector<std::pair<int, bool>>> part_boundary_;// size = part_num_; let k = part_boundary_[i][j], contact_polyline_[k] is the j-th polyline boundary of part i; bool gives the orientation of the polyline(follows the polyline direction or not)
	vector<bool> is_part_closed_;// size = part_num_; whether the part boundary polylines form closed loops; open loops can happen if base surface is open

	// ###################################################################################################
	// NOTE!!!!!!! need to modify copy constructor and assignment operator if new data members are added
	// ###################################################################################################
	// built meshes

};

