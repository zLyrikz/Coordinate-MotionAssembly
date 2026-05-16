#include "BaseSurface.h"
#include "Utility/HelpFunc.h"
#include <Eigen/Geometry>
//#include <igl/per_vertex_normals.h>

using std::cout;
using std::endl;

BaseSurface::BaseSurface()
{
}

BaseSurface::BaseSurface(const OpenPolyMesh& _base_mesh)
{
	base_surface_ = _base_mesh;

	if (!base_surface_.has_face_normals())
	{
		base_surface_.request_face_normals();
		//cout << "WARNING BaseSurface::BaseSurface: face normals not given! automatic compute may give opposite direction" << endl;
	}
	base_surface_.update_face_normals();

	if (!base_surface_.has_vertex_normals())
	{
		base_surface_.request_vertex_normals();
	}
	base_surface_.update_vertex_normals();

	UpdateDefaultOffsetDirections();
	tilt_angle_.resize(base_surface_.n_edges(), 0.0);
}

//BaseSurface::BaseSurface(const BaseSurface& _base_surface)
//{
//	base_surface_ = _base_surface.base_surface_;
//	default_offset_directions_ = _base_surface.default_offset_directions_;
//	tilt_angle_ = _base_surface.tilt_angle_;
//	tilt_angle_limit_ = _base_surface.tilt_angle_limit_;
//	offset_directions_ = _base_surface.offset_directions_;
//	shell_blocks_ = _base_surface.shell_blocks_;
//	shell_ = _base_surface.shell_;
//
//	if (!base_surface_.has_face_normals())
//	{
//		base_surface_.request_face_normals();
//		//cout << "WARNING BaseSurface::BaseSurface: face normals not given! automatic compute may give opposite direction" << endl;
//	}
//	base_surface_.update_face_normals();
//
//	if (!base_surface_.has_vertex_normals())
//	{
//		base_surface_.request_vertex_normals();
//	}
//	base_surface_.update_vertex_normals();
//}
//
//BaseSurface& BaseSurface::operator=(const BaseSurface& _base_surface)
//{
//	if (this != &_base_surface)
//	{
//		base_surface_ = _base_surface.base_surface_;
//		default_offset_directions_ = _base_surface.default_offset_directions_;
//		tilt_angle_ = _base_surface.tilt_angle_;
//		tilt_angle_limit_ = _base_surface.tilt_angle_limit_;
//		offset_directions_ = _base_surface.offset_directions_;
//		shell_blocks_ = _base_surface.shell_blocks_;
//		shell_ = _base_surface.shell_;
//
//		if (!base_surface_.has_face_normals())
//		{
//			base_surface_.request_face_normals();
//			//cout << "WARNING BaseSurface::BaseSurface: face normals not given! automatic compute may give opposite direction" << endl;
//		}
//		base_surface_.update_face_normals();
//
//		if (!base_surface_.has_vertex_normals())
//		{
//			base_surface_.request_vertex_normals();
//		}
//		base_surface_.update_vertex_normals();
//	}
//	return *this;
//}

// a global function to compare two OpenPolyMesh objects for equality
static bool CompareOpenPolyMesh(const OpenPolyMesh& m1, const OpenPolyMesh& m2) {
	if (m1.n_vertices() != m2.n_vertices()) {
		cout << "BaseSurface::CompareOpenPolyMesh: n_vertices differ (" << m1.n_vertices() << " vs " << m2.n_vertices() << ")" << endl;
		return false;
	}
	if (m1.n_faces() != m2.n_faces()) {
		cout << "BaseSurface::CompareOpenPolyMesh: n_faces differ (" << m1.n_faces() << " vs " << m2.n_faces() << ")" << endl;
		return false;
	}

	// Compare vertex positions
	for (auto v_it1 = m1.vertices_begin(), v_it2 = m2.vertices_begin();
		v_it1 != m1.vertices_end() && v_it2 != m2.vertices_end();
		++v_it1, ++v_it2) {
		auto p1 = m1.point(*v_it1);
		auto p2 = m2.point(*v_it2);
		if ((p1 - p2).norm() > 1e-8) {
			cout << "BaseSurface::CompareOpenPolyMesh: vertex position differ at idx " << v_it1->idx() << endl;
			return false;
		}
	}

	// Compare face indices
	for (auto f_it1 = m1.faces_begin(), f_it2 = m2.faces_begin();
		f_it1 != m1.faces_end() && f_it2 != m2.faces_end();
		++f_it1, ++f_it2) {
		std::vector<int> idx1, idx2;
		for (auto fv_it1 = m1.cfv_begin(*f_it1); fv_it1.is_valid(); ++fv_it1)
			idx1.push_back(fv_it1->idx());
		for (auto fv_it2 = m2.cfv_begin(*f_it2); fv_it2.is_valid(); ++fv_it2)
			idx2.push_back(fv_it2->idx());
		if (idx1 != idx2) {
			cout << "BaseSurface::CompareOpenPolyMesh: face indices differ at face idx " << f_it1->idx() << endl;
			return false;
		}
	}
	return true;
}

//bool BaseSurface::operator==(const BaseSurface& other) const {
//	bool is_same = true;
//
//	if (!CompareOpenPolyMesh(this->base_surface_, other.base_surface_)) {
//		cout << "BaseSurface::operator==: base_surface_ differs" << endl;
//		//return false;
//		is_same = false;
//	}
//
//	if (default_offset_directions_.size() != other.default_offset_directions_.size()) {
//		cout << "BaseSurface::operator==: default_offset_directions_ size differs ("
//			<< default_offset_directions_.size() << " vs " << other.default_offset_directions_.size() << ")" << endl;
//		//return false; 
//		is_same = false;
//	}
//	else
//	{
//		for (size_t i = 0; i < default_offset_directions_.size(); ++i)
//			if ((default_offset_directions_[i] - other.default_offset_directions_[i]).norm() > 0.0) {
//				cout << "BaseSurface::operator==: default_offset_directions_ differ at idx " << i << endl;
//				//return false;
//				is_same = false;
//
//			}
//	}
//
//	if (tilt_angle_.size() != other.tilt_angle_.size()) {
//		cout << "BaseSurface::operator==: tilt_angle_ size differs ("
//			<< tilt_angle_.size() << " vs " << other.tilt_angle_.size() << ")" << endl;
//		//return false;
//		is_same = false;
//
//	}
//	else
//	{
//		for (size_t i = 0; i < tilt_angle_.size(); ++i)
//			if (std::abs(tilt_angle_[i] - other.tilt_angle_[i]) > 0.0) {
//				cout << "BaseSurface::operator==: tilt_angle_ differ at idx " << i << endl;
//				//return false;
//				is_same = false;
//
//			}
//	}
//
//	if (tilt_angle_limit_.size() != other.tilt_angle_limit_.size()) {
//		cout << "BaseSurface::operator==: tilt_angle_limit_ size differs ("
//			<< tilt_angle_limit_.size() << " vs " << other.tilt_angle_limit_.size() << ")" << endl;
//		//return false;
//		is_same = false;
//	}
//	else
//	{
//		for (size_t i = 0; i < tilt_angle_limit_.size(); ++i)
//			if (std::abs(tilt_angle_limit_[i][0] - other.tilt_angle_limit_[i][0]) > 0.0 ||
//				std::abs(tilt_angle_limit_[i][1] - other.tilt_angle_limit_[i][1]) > 0.0) {
//				cout << "BaseSurface::operator==: tilt_angle_limit_ differ at idx " << i << endl;
//				//return false;
//				is_same = false;
//
//			}
//	}
//
//	if (offset_directions_.size() != other.offset_directions_.size()) {
//		cout << "BaseSurface::operator==: offset_directions_ size differs ("
//			<< offset_directions_.size() << " vs " << other.offset_directions_.size() << ")" << endl;
//		//return false;
//		is_same = false;
//
//	}
//	else
//	{
//		for (size_t i = 0; i < offset_directions_.size(); ++i)
//			if ((offset_directions_[i] - other.offset_directions_[i]).norm() > 0.0) {
//				cout << "BaseSurface::operator==: offset_directions_ differ at idx " << i << endl;
//				//return false;
//				is_same = false;
//			}
//	}
//
//
//	if (shell_blocks_.size() != other.shell_blocks_.size()) {
//		cout << "BaseSurface::operator==: shell_blocks_ size differs ("
//			<< shell_blocks_.size() << " vs " << other.shell_blocks_.size() << ")" << endl;
//		//return false;
//		is_same = false;
//	}
//	for (size_t i = 0; i < shell_blocks_.size(); ++i)
//		if (!CompareOpenPolyMesh(shell_blocks_[i], other.shell_blocks_[i])) {
//			cout << "BaseSurface::operator==: shell_blocks_ differ at idx " << i << endl;
//			//return false;
//			is_same = false;
//		}
//
//	if (!CompareOpenPolyMesh(shell_, other.shell_)) {
//		cout << "BaseSurface::operator==: shell_ differs" << endl;
//		//return false;
//		is_same = false;
//	}
//
//	//return true;
//	return is_same;
//}

BaseSurface::~BaseSurface()
{
}

void BaseSurface::SetTiltAngle_UpdateOffsetDirection(const std::vector<double>& _tilt_angle)
{
	if (_tilt_angle.size() != base_surface_.n_edges())
	{
		cout << "!!!!!!!!!!!WARNING !!!!!!!!!!!!!!!!!!!!!! BaseSurface::SetTiltAngle: tilt angle size not match base surface edge number!" << endl;
	}
	else
	{
		tilt_angle_ = _tilt_angle;
		CopmuteOffsetDirection(offset_directions_);
	}
}

void BaseSurface::ComputeShellBlocks(double _offset_distance, bool _compute_offset_direction)
{
	// shell is the solid formed by offsetting the base surface along the offset direction
	// each face will have a offset face as a block
	shell_blocks_.clear();
	if (_compute_offset_direction)
	{
		CopmuteOffsetDirection(offset_directions_);
	}

	for (auto f_it = base_surface_.faces_begin(); f_it != base_surface_.faces_end(); ++f_it)
	{
		//if ((*f_it).idx() != 0)
		//{
		//	continue;// debug
		//}
		shell_blocks_.push_back(OpenPolyMesh());

		// add the base vertex and face
		std::vector<OpenMesh::VertexHandle> base_v_handles;
		for (auto v_it = base_surface_.fv_ccwiter(*f_it); v_it.is_valid(); ++v_it)
		{
			auto v = base_surface_.point(*v_it);
			auto v_handle = shell_blocks_.back().add_vertex(v);
			base_v_handles.push_back(v_handle);
		}
		shell_blocks_.back().add_face(base_v_handles);

		// add offset vertex and face
		// the vertex offset along the direction of the intersection line of the two offset faces
		std::vector<OpenMesh::VertexHandle> offset_v_handles;
		for (auto v_it = base_surface_.fv_cwiter(*f_it); v_it.is_valid(); ++v_it)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         
		{
			// compute the intersection line of the two offset faces!!!!!!!!!! this is somehow not easy
			// get the two halfedges of the vertex that is in the face
			OpenMesh::SmartHalfedgeHandle hafledge_left;
			OpenMesh::SmartHalfedgeHandle hafledge_right;
			for (auto h_it = base_surface_.fh_ccwbegin(*f_it); h_it != base_surface_.fh_ccwend(*f_it); ++h_it)
			{
				if (base_surface_.to_vertex_handle(*h_it) == *v_it)
				{
					hafledge_left = *h_it;
					hafledge_right = base_surface_.next_halfedge_handle(*h_it);
					assert(base_surface_.from_vertex_handle(hafledge_right) == base_surface_.to_vertex_handle(hafledge_left));
					break;
				}
			}

			OpenMesh::Vec3d intersection_line;
			TwoEdgeOffsetIntersectionLine(intersection_line, hafledge_left, hafledge_right);
			{
				//auto hafledge_left_vector = base_surface_.point(base_surface_.to_vertex_handle(hafledge_left)) - base_surface_.point(base_surface_.from_vertex_handle(hafledge_left));
				//auto hafledge_right_vector = base_surface_.point(base_surface_.to_vertex_handle(hafledge_right)) - base_surface_.point(base_surface_.from_vertex_handle(hafledge_right));
				////Eigen::Vector3d hafledge_left_eigen(hafledge_left_vector[0], hafledge_left_vector[1], hafledge_left_vector[2]);
				////Eigen::Vector3d hafledge_right_eigen(hafledge_right_vector[0], hafledge_right_vector[1], hafledge_right_vector[2]);
				//const Eigen::Vector3d& left_edge_offset_direction = offset_directions_[base_surface_.edge_handle(hafledge_left).idx()];
				//const Eigen::Vector3d& right_edge_offset_direction = offset_directions_[base_surface_.edge_handle(hafledge_right).idx()];
				//OpenMesh::VectorT<double,3> left_edge_offset_direction_openmesh(left_edge_offset_direction[0], left_edge_offset_direction[1], left_edge_offset_direction[2]);
				//OpenMesh::VectorT<double, 3> right_edge_offset_direction_openmesh(right_edge_offset_direction[0], right_edge_offset_direction[1], right_edge_offset_direction[2]);
				////Eigen::Vector3d left_offset_face_normal = (left_edge_offset_direction.cross(hafledge_left_eigen)).normalized();
				////Eigen::Vector3d right_offset_face_normal = (right_edge_offset_direction.cross(hafledge_right_eigen)).normalized();
				//auto left_offset_face_normal = (left_edge_offset_direction_openmesh.cross(hafledge_left_vector)).normalized();
				//auto right_offset_face_normal = (right_edge_offset_direction_openmesh.cross(hafledge_right_vector)).normalized();
				//auto intersection_line = left_offset_face_normal.cross(right_offset_face_normal);
				//if (intersection_line.norm() < 1e-6)
				//{
				//	// the two offset faces are parallel, use the one of the two offset directions
				//	intersection_line = left_edge_offset_direction_openmesh;
				//}
				//intersection_line.normalize();
				// 
			}

			// the intersection line should be the opposite direction of the normal of the base face
			if (intersection_line.dot(base_surface_.normal(*f_it)) > 0)
			{
				intersection_line = -intersection_line;
			}

			// offset the vertex
			double intersection_line_length_along_face_normal = intersection_line.dot(-base_surface_.normal(*f_it));
			auto offset_vertex = base_surface_.point(*v_it) + intersection_line * _offset_distance / intersection_line_length_along_face_normal;
			auto v_handle = shell_blocks_.back().add_vertex(offset_vertex);
			offset_v_handles.push_back(v_handle);
		}
		shell_blocks_.back().add_face(offset_v_handles);

		// add face between base and offset vertices
		// reverse the order of offset_v_handles, because the offset_v_handles is added in cw order, while the base_v_handles is ccw order
		std::reverse(offset_v_handles.begin(), offset_v_handles.end());
		for (int i = 0; i < base_v_handles.size(); ++i)
		{
			shell_blocks_.back().add_face(base_v_handles[(i + 1) % base_v_handles.size()], base_v_handles[i], offset_v_handles[i]);

			shell_blocks_.back().add_face(offset_v_handles[i], offset_v_handles[(i + 1) % offset_v_handles.size()], base_v_handles[(i + 1) % base_v_handles.size()]);
		}
	}


}

void BaseSurface::ComputeShell(double _offset_distance, bool _compute_offset_direction)
{
	// shell is simply the union of all blocks
	ComputeShellBlocks(_offset_distance, _compute_offset_direction);

	//shell_ = shell_blocks_[0];//debug

	shell_.clear();
	for (auto& block : shell_blocks_)
	{
		std::vector<OpenPolyMesh::VertexHandle> v_handles;
		for (auto v_it = block.vertices_begin(); v_it != block.vertices_end(); ++v_it)
		{
			auto v = block.point(*v_it);
			v_handles.push_back(shell_.add_vertex(v));
		}
		for (auto f_it = block.faces_begin(); f_it != block.faces_end(); ++f_it)
		{
			std::vector<OpenPolyMesh::VertexHandle> face_v_handles;
			for (auto fv_it = block.fv_ccwiter(*f_it); fv_it.is_valid(); ++fv_it)
			{
				face_v_handles.push_back(v_handles[(*fv_it).idx()]);
			}
			shell_.add_face(face_v_handles);
		}
	}

}

void BaseSurface::CopmuteOffsetDirection(std::vector<Eigen::Vector3d>& _offset_directions) const
{
	_offset_directions.clear();
	_offset_directions.reserve(base_surface_.n_edges());

	// rotate the default offset direction by tilt angle
	// the rotation axis is the first halfedge of the edge
	for (auto e_it = base_surface_.edges_begin(); e_it != base_surface_.edges_end(); ++e_it)
	{
		auto h_it = base_surface_.halfedge_handle(*e_it, 0);
		auto v_to = base_surface_.point(base_surface_.to_vertex_handle(h_it));
		auto v_from = base_surface_.point(base_surface_.from_vertex_handle(h_it));
		auto edge_direction = (v_to - v_from).normalized();
		Eigen::Vector3d axis(edge_direction[0], edge_direction[1], edge_direction[2]);

		double tilt_angle = tilt_angle_[(*e_it).idx()];
		Eigen::AngleAxisd rotation(tilt_angle, axis);
		_offset_directions.push_back(rotation * default_offset_directions_[(*e_it).idx()]);
	}

}

void BaseSurface::UpdateDefaultOffsetDirections()
{
	if (!base_surface_.has_face_normals())
	{
		base_surface_.request_face_normals();
	}
	base_surface_.update_face_normals();

	if (!base_surface_.has_vertex_normals())
	{
		base_surface_.request_vertex_normals();
	}
	base_surface_.update_vertex_normals();

	default_offset_directions_.clear();

	default_offset_directions_.reserve(base_surface_.n_edges());
	for (auto e_it = base_surface_.edges_begin(); e_it != base_surface_.edges_end(); ++e_it)
	{

		auto h_it = base_surface_.halfedge_handle(*e_it, 0);
		auto f0 = base_surface_.face_handle(h_it);
		auto f1 = base_surface_.opposite_face_handle(h_it);
		if (f1.is_valid())
		{
			auto n0 = base_surface_.normal(f0);
			auto n1 = base_surface_.normal(f1);

			auto n = -(n0 + n1).normalized();
			default_offset_directions_.push_back(Eigen::Vector3d(n[0], n[1], n[2]));
		}
		else
		{
			auto n = -base_surface_.normal(f0);
			default_offset_directions_.push_back(Eigen::Vector3d(n[0], n[1], n[2]));
		}

		if (f0.is_valid() == false)
		{
			cout << "!!!!!!!!!!!!!ERROR:: BaseSurface::UpdateDefaultOffsetDirections: f0.is_valid() == false, but the code assumes it has face!" << endl;
		}
	}
	

	offset_directions_ = default_offset_directions_;

	// compute tilt_angle_limit_
	if (0)
	{
		tilt_angle_limit_.clear();
		tilt_angle_limit_.reserve(base_surface_.n_edges());
		for (auto e_it = base_surface_.edges_begin(); e_it != base_surface_.edges_end(); ++e_it)
		{
			auto h_it = base_surface_.halfedge_handle(*e_it, 0);
			auto f0 = base_surface_.face_handle(h_it);
			auto f1 = base_surface_.opposite_face_handle(h_it);
			if (f0.is_valid() == false)
			{
				cout << "!!!!!!!!!!!!!ERROR:: BaseSurface::UpdateDefaultOffsetDirections: f0.is_valid() == false, but the code assumes it has face!" << endl;
				tilt_angle_limit_.push_back({ 0.0, 0.0 });
				continue;
			}
			if (f1.is_valid())
			{
				auto f0_v_to = base_surface_.point(base_surface_.to_vertex_handle(h_it));
				auto f0_v_from = base_surface_.point(base_surface_.from_vertex_handle(h_it));
				auto edge_direction_f0 = (f0_v_to - f0_v_from).normalized();
				auto n0 = base_surface_.normal(f0);
				auto limit_offset_direction_f0 = n0.cross(edge_direction_f0).normalized();
				Eigen::Vector3d limit_offset_direction_f0_eigen(limit_offset_direction_f0[0], limit_offset_direction_f0[1], limit_offset_direction_f0[2]);

				auto edge_direction_f1 = -edge_direction_f0;
				auto n1 = base_surface_.normal(f1);
				auto limit_offset_direction_f1 = n1.cross(edge_direction_f1).normalized();
				Eigen::Vector3d limit_offset_direction_f1_eigen(limit_offset_direction_f1[0], limit_offset_direction_f1[1], limit_offset_direction_f1[2]);

				// the tilt angle rotation axis is based on base_surface_.halfedge_handle(*e_it, 0) for both side
				Eigen::Vector3d axis(edge_direction_f0[0], edge_direction_f0[1], edge_direction_f0[2]);
				double angle_f0 = ClockwiseAngleBetweenVectors(default_offset_directions_[(*e_it).idx()], limit_offset_direction_f0_eigen, axis);
				double angle_f1 = ClockwiseAngleBetweenVectors(default_offset_directions_[(*e_it).idx()], limit_offset_direction_f1_eigen, axis);

				// becasue the rotation axis is based on halfedge of f0, so angle_f0 should be larger than angle_f1
				// adjust angle_f1, so that it is in [-pi, pi]
				if (isnan(angle_f0))
				{
					cout << "!!!!!!!!!!!WARNING !!!!!!!!!!!!!!!!!!!!!! BaseSurface::UpdateDefaultOffsetDirections: angle_f0 is nan!" << endl;
					angle_f0 = 0.0;
				}
				if (isnan(angle_f1))
				{
					cout << "!!!!!!!!!!!WARNING !!!!!!!!!!!!!!!!!!!!!! BaseSurface::UpdateDefaultOffsetDirections: angle_f1 is nan!" << endl;
					angle_f1 = 0.0;
				}
				while (angle_f1 < -M_PI)
				{
					angle_f1 += 2 * M_PI;
				}
				while (angle_f1 > M_PI)
				{
					angle_f1 -= 2 * M_PI;
				}
				// adjust angle so that angle_f0 > angle_f1
				while (angle_f0 < angle_f1)
				{
					angle_f0 += 2 * M_PI;
				}
				assert(angle_f0 >= -M_PI - 1e-5);
				assert(angle_f0 <= M_PI + 1e-5);

				tilt_angle_limit_.push_back({ angle_f1, angle_f0 });
			}
			else
			{
				auto f0_v_to = base_surface_.point(base_surface_.to_vertex_handle(h_it));
				auto f0_v_from = base_surface_.point(base_surface_.from_vertex_handle(h_it));
				auto edge_direction_f0 = (f0_v_to - f0_v_from).normalized();
				auto n0 = base_surface_.normal(f0);
				auto limit_offset_direction_f0 = n0.cross(edge_direction_f0).normalized();
				Eigen::Vector3d limit_offset_direction_f0_eigen(limit_offset_direction_f0[0], limit_offset_direction_f0[1], limit_offset_direction_f0[2]);

				// the tilt angle rotation axis is based on base_surface_.halfedge_handle(*e_it, 0) for both side
				Eigen::Vector3d axis(edge_direction_f0[0], edge_direction_f0[1], edge_direction_f0[2]);
				double angle_f0 = ClockwiseAngleBetweenVectors(default_offset_directions_[(*e_it).idx()], limit_offset_direction_f0_eigen, axis);
				double angle_f1 = angle_f0 - M_PI; // this side is invalid, so set a boundary

				// becasue the rotation axis is based on halfedge of f0, so angle_f0 should be larger than angle_f1
				while (angle_f1 < -M_PI)
				{
					angle_f1 += 2 * M_PI;
				}
				while (angle_f1 > M_PI)
				{
					angle_f1 -= 2 * M_PI;
				}
				// adjust angle so that angle_f0 > angle_f1
				while (angle_f0 < angle_f1)
				{
					angle_f0 += 2 * M_PI;
				}
				assert(angle_f0 >= -M_PI - 1e-5);
				assert(angle_f0 <= M_PI + 1e-5);

				tilt_angle_limit_.push_back({ angle_f1, angle_f0 });
			}


		}
	}
}

void BaseSurface::TwoEdgeOffsetIntersectionLine(OpenMesh::Vec3d& _intersection_line, const OpenMesh::HalfedgeHandle& _hafledge0, const OpenMesh::HalfedgeHandle& _hafledge1, 
	RenderElements* _render, bool _debug)
{
	if (offset_directions_.size() == 0)
	{
		CopmuteOffsetDirection(offset_directions_);
	}
	auto hafledge_left_vector = base_surface_.point(base_surface_.to_vertex_handle(_hafledge0)) - base_surface_.point(base_surface_.from_vertex_handle(_hafledge0));
	auto hafledge_right_vector = base_surface_.point(base_surface_.to_vertex_handle(_hafledge1)) - base_surface_.point(base_surface_.from_vertex_handle(_hafledge1));
	const Eigen::Vector3d& left_edge_offset_direction = offset_directions_[base_surface_.edge_handle(_hafledge0).idx()];
	const Eigen::Vector3d& right_edge_offset_direction = offset_directions_[base_surface_.edge_handle(_hafledge1).idx()];
	OpenMesh::VectorT<double, 3> left_edge_offset_direction_openmesh(left_edge_offset_direction[0], left_edge_offset_direction[1], left_edge_offset_direction[2]);
	OpenMesh::VectorT<double, 3> right_edge_offset_direction_openmesh(right_edge_offset_direction[0], right_edge_offset_direction[1], right_edge_offset_direction[2]);
	auto left_offset_face_normal = (left_edge_offset_direction_openmesh.cross(hafledge_left_vector)).normalized();
	auto right_offset_face_normal = (right_edge_offset_direction_openmesh.cross(hafledge_right_vector)).normalized();
	_intersection_line = left_offset_face_normal.cross(right_offset_face_normal);
	if (_debug)
	{
		cout << "_intersection_line = " << _intersection_line << endl;
		cout << "_intersection_line.norm() = " << _intersection_line.norm() << endl;
		cout << "left_offset_face_normal = " << left_offset_face_normal << endl;
		cout << "right_offset_face_normal = " << right_offset_face_normal << endl;

		if (_render != nullptr)
		{
			// draw left_offset_face_normal and right_offset_face_normal (convert to eigen)
			// set the start point to be the center of the edge
			auto hafledge_left_center = (base_surface_.point(base_surface_.to_vertex_handle(_hafledge0)) + base_surface_.point(base_surface_.from_vertex_handle(_hafledge0))) / 2.0;
			auto hafledge_right_center = (base_surface_.point(base_surface_.to_vertex_handle(_hafledge1)) + base_surface_.point(base_surface_.from_vertex_handle(_hafledge1))) / 2.0;
			Eigen::Vector3d hafledge_left_center_eigen(hafledge_left_center[0], hafledge_left_center[1], hafledge_left_center[2]);
			Eigen::Vector3d hafledge_right_center_eigen(hafledge_right_center[0], hafledge_right_center[1], hafledge_right_center[2]);
			Eigen::Vector3d left_offset_face_normal_eigen(left_offset_face_normal[0], left_offset_face_normal[1], left_offset_face_normal[2]);
			Eigen::Vector3d right_offset_face_normal_eigen(right_offset_face_normal[0], right_offset_face_normal[1], right_offset_face_normal[2]);
			Eigen::Vector3d p1 = hafledge_left_center_eigen + left_offset_face_normal_eigen;
			_render->AddEdge(hafledge_left_center_eigen, p1, Eigen::Vector3d(0, 1, 0));
			Eigen::Vector3d p2 = hafledge_right_center_eigen + right_offset_face_normal_eigen;
			_render->AddEdge(hafledge_right_center_eigen, p2, Eigen::Vector3d(0, 1, 0));

		}
	}
	
	double angle_between_normals = std::acos(left_offset_face_normal.dot(right_offset_face_normal));
	double angle_tolerance = 1e-1; // about 6 degree
	//double angle_tolerance = 5e-2; // about 3 degree
	if (_intersection_line.norm() < 1e-3 || std::abs(angle_between_normals) < angle_tolerance || std::abs(angle_between_normals - M_PI) < angle_tolerance)
	{
		//cout << "BaseSurface::TwoEdgeOffsetIntersectionLine : the two offset faces are parallel, use average of face normals" << endl;
		//// the two offset faces are parallel, use the average of face normals
		//const auto& f0 = base_surface_.face_handle(_hafledge0);
		//const auto& f1 = base_surface_.face_handle(_hafledge1);
		//const auto& n0 = base_surface_.normal(f0);
		//const auto& n1 = base_surface_.normal(f1);
		//_intersection_line = -(n0 + n1).normalized();
		_intersection_line = (left_edge_offset_direction_openmesh.normalized() + right_edge_offset_direction_openmesh.normalized()).normalized();


		// the two offset faces are parallel, use the one of the two offset directions
		//_intersection_line = left_edge_offset_direction_openmesh;
	}
	_intersection_line.normalize();
}
