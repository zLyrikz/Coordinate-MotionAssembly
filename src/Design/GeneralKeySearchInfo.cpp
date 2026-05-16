#include "GeneralKeySearchInfo.h"
#include "Disassembly/ContactGraph.h"
#include "Disassembly/UniqueSolutionTest.h"
#include <memory>
#include <CGAL/Polygon_mesh_processing/intersection.h>
typedef boost::graph_traits<SurfaceMeshExact>::vertex_descriptor vertex_descriptor_exact;
typedef boost::graph_traits<SurfaceMeshExact>::edge_descriptor edge_descriptor_exact;
typedef boost::graph_traits<SurfaceMeshExact>::halfedge_descriptor halfedge_descriptor_exact;
typedef boost::graph_traits<SurfaceMeshExact>::face_descriptor face_descriptor_exact;
using std::vector;
using std::shared_ptr;
using std::make_shared;
using std::cout;
using std::endl;
GeneralKeySearchInfo::GeneralKeySearchInfo(const ContactModel* _initial_contact_model, const PartGraph* _part_graph, double _lp_tolerance, double _tolerance_t, double _rank_tolerance, double _tolerance_equal)
{
	initial_contact_ = _initial_contact_model;
	part_graph_ = _part_graph;
	contact_ = *_initial_contact_model;
	lp_tolerance_ = _lp_tolerance;
	tolerance_t_ = _tolerance_t;
	rank_tolerance_ = _rank_tolerance;
	tolerance_equal_ = _tolerance_equal;
	is_region_cannot_touch_set_ = false;
	cannot_touched_constraints_bound_ = { -1e10, 0.0 };// default
	center_order_built_in_ = false;
	//if (part_graph_->GetPartNum() > 6)
	if (part_graph_->GetPartNum() >= 5)
	{
		center_order_built_in_ = true;
	}

	vector<vector<const ContactModel::KeyContact*>> key_contacts = initial_contact_->GetKeyContacts();
	key_contact_pair_num_ = key_contacts.size();
	each_pair_contact_num_.resize(key_contact_pair_num_);
	for (int iPair = 0; iPair < key_contacts.size(); ++iPair)
	{
		each_pair_contact_num_[iPair] = key_contacts[iPair].size();
	}
	junction_num_ = initial_contact_->GetJunctionPoints()->size();
	parameter_num_ = 0;
	for (int iPair = 0; iPair < key_contact_pair_num_; ++iPair)
	{
		parameter_num_ += each_pair_contact_num_[iPair] * 5;
	}
	parameter_num_ += junction_num_ * 3;

	box_constraints_.fill({ 0.0, 0.0 });// initialization

	center_minimal_gap_.resize(key_contact_pair_num_);
	for (int iPair = 0; iPair < key_contact_pair_num_; ++iPair)
	{
		if (each_pair_contact_num_[iPair] >= 1)
		{
			center_minimal_gap_[iPair].resize(each_pair_contact_num_[iPair] - 1);
			for (int iGap = 0; iGap < each_pair_contact_num_[iPair] - 1; ++iGap)
			{
				center_minimal_gap_[iPair][iGap] = 0.002; // default a small value
			}
		}
		else
		{
			center_minimal_gap_[iPair].resize(0);
		}
	}

	if (center_order_built_in_ == false)
	{
		for (int iPair = 0; iPair < key_contact_pair_num_; ++iPair)
		{
			for (int iContact = 1; iContact < each_pair_contact_num_[iPair]; ++iContact)
			{
				center_order_constraints_bound_.push_back({ 0.0, 1e10 });// lower bound, upper bound
			}
		}
	}

	// -----------------------------------------------------------------------------
	// compute the target packed velocity (the unique solution)
	// -----------------------------------------------------------------------------
	// construct the contact graph
	shared_ptr<ContactGraph<double>> contact_graph;
	contact_graph = make_shared<ContactGraph<double>>();
	vector<bool> atboundary;
	atboundary.assign(part_graph_->GetPartNum(), false);
	int fixed_part_id = 0; // set the first part as fixed part
	atboundary[fixed_part_id] = true;
	contact_graph->buildAbstractGraph(part_graph_->GetPartNum(), *initial_contact_, atboundary);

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
			cout << "!!!!!!!!!!ERROR!!!!!!!!!!!!!!! GeneralKeySearchInfo::GeneralKeySearchInfo: error, fixed part is dynamic" << endl;
			assert(false);
		}
	}

}

void GeneralKeySearchInfo::UpdateContact(const Eigen::VectorXd& _x)
{
	int count_index = 0;
	// update junction points
	for (int iJunction = 0; iJunction < junction_num_; ++iJunction)
	{
		double u = _x[count_index];
		count_index++;
		double v = _x[count_index];
		count_index++;
		double w = _x[count_index];
		count_index++;
		contact_.UpdateJunctionPoint(iJunction, u, v, w);
	}

	if (center_order_built_in_ == false)
	{
		// update key contacts
		for (int iPair = 0; iPair < key_contact_pair_num_; ++iPair)
		{
			for (int iContact = 0; iContact < each_pair_contact_num_[iPair]; ++iContact)
			{
				double t = _x[count_index];
				count_index++;
				double offset_up_down = _x[count_index];
				count_index++;
				double l_forward = _x[count_index];
				count_index++;
				double l_back = _x[count_index];
				count_index++;
				double angle = _x[count_index];
				count_index++;

				contact_.UpdateKeyContact(iPair, iContact, t, offset_up_down, l_forward, l_back, angle);

			}
		}
	}
	else
	{
		// update key contacts with center order constraints
		for (int iPair = 0; iPair < key_contact_pair_num_; ++iPair)
		{
			vector<double> t_values;
			vector<double> offset_up_down_values;
			vector<double> l_forward_values;
			vector<double> l_back_values;
			vector<double> angle_values;
			t_values.reserve(each_pair_contact_num_[iPair]);
			offset_up_down_values.reserve(each_pair_contact_num_[iPair]);
			l_forward_values.reserve(each_pair_contact_num_[iPair]);
			l_back_values.reserve(each_pair_contact_num_[iPair]);
			angle_values.reserve(each_pair_contact_num_[iPair]);
			for (int iContact = 0; iContact < each_pair_contact_num_[iPair]; ++iContact)
			{
				double t = _x[count_index];
				count_index++;
				double offset_up_down = _x[count_index];
				count_index++;
				double l_forward = _x[count_index];
				count_index++;
				double l_back = _x[count_index];
				count_index++;
				double angle = _x[count_index];
				count_index++;

				t_values.push_back(t);
				offset_up_down_values.push_back(offset_up_down);
				l_forward_values.push_back(l_forward);
				l_back_values.push_back(l_back);
				angle_values.push_back(angle);
			}

			double max_t = 0.0;
			for (int iT = 0; iT < t_values.size(); ++iT)
			{
				if (t_values[iT] > max_t)
				{
					max_t = t_values[iT];
				}
			}
			double min_t = 1e10;
			for (int iT = 0; iT < t_values.size(); ++iT)
			{
				if (t_values[iT] < min_t)
				{
					min_t = t_values[iT];
				}
			}
			double margin = min_t;
			// center_t_values is the t values accumulated up, so that the order constraints are satisfied naturally
			vector<double> center_t_values;
			center_t_values.resize(each_pair_contact_num_[iPair]);
			center_t_values[0] = t_values[0] /*+ margin*/;
			for (int iContact = 1; iContact < each_pair_contact_num_[iPair]; ++iContact)
			{
				double minimal_gap = center_minimal_gap_[iPair][iContact - 1];
				center_t_values[iContact] =  center_t_values[iContact - 1] + t_values[iContact] + minimal_gap;
			}
			double sum_t_n_gap = center_t_values.back() + margin;// leave a margin
			//for (int iContact = 1; iContact < each_pair_contact_num_[iPair]; ++iContact)
			//{
			//	double minimal_gap = center_minimal_gap_[iPair][iContact - 1];
			//	sum_t_n_gap += t_values[iContact] + minimal_gap;
			//}
			//sum_t_n_gap += t_values.back();
			// scale the center_t to [0,1]
			for (int iT = 0; iT < center_t_values.size(); ++iT)
			{
				center_t_values[iT] /= sum_t_n_gap;
				if (center_t_values[iT] < 0.0 || center_t_values[iT] > 1.0)
				{
					cout << "!!!!!!!!!!ERROR!!!!!!!!!!!!!!! GeneralKeySearchInfo::UpdateContact: center_t_values out of range = " << center_t_values[iT] << endl;
				}
			}


			// update contact model
			for (int iContact = 0; iContact < each_pair_contact_num_[iPair]; ++iContact)
			{
				contact_.UpdateKeyContact(iPair, iContact, center_t_values[iContact], offset_up_down_values[iContact],
					l_forward_values[iContact], l_back_values[iContact], angle_values[iContact]);
			}
		}
	}
}

void GeneralKeySearchInfo::FullUpdateContact(const Eigen::VectorXd& _x)
{
	UpdateContact(_x);
	contact_.UpdateContactPolylines_DefaultOffsetDirection();
}

void GeneralKeySearchInfo::SetBoxConstraints(const array<array<double, 2>, 8>& _box_constraints)
{
	box_constraints_ = _box_constraints;
}

void GeneralKeySearchInfo::SetRegionCannotTouched(const SurfaceMeshExact& _region)
{
	is_region_cannot_touch_set_ = true;
	region_cannot_touched_ = _region;
	cannot_touched_constraints_bound_ = { -1e10, 0.0 };// lower bound, upper bound
}

double GeneralKeySearchInfo::UniqueSolutionMeasure() const
{
	// construct the contact graph
	shared_ptr<ContactGraph<double>> contact_graph;
	contact_graph = make_shared<ContactGraph<double>>();
	vector<bool> atboundary;
	atboundary.assign(part_graph_->GetPartNum(), false);
	atboundary[0] = true;
	contact_graph->buildAbstractGraph(part_graph_->GetPartNum(), contact_, atboundary);

	bool is_2D = false;
	bool is_translation_only = false;
	UniqueSolutionTest unique_solution_test(target_packed_velocity_, contact_graph, is_2D, tolerance_equal_, is_translation_only);

	double linear_program_value = 0.0;
	int unique_id = unique_solution_test.LinearProgramValue(lp_tolerance_, tolerance_t_, rank_tolerance_, linear_program_value, nullptr, false);

	return linear_program_value;
}

void GeneralKeySearchInfo::CenterOrderConstraints(vector<double>& _constraint_values) const
{
	_constraint_values.clear();
	if (center_order_built_in_ == false)
	{
		for (int iPair = 0; iPair < key_contact_pair_num_; ++iPair)
		{
			for (int iContact = 1; iContact < each_pair_contact_num_[iPair]; ++iContact)
			{
				double previous_t = contact_.GetKeyContacts()[iPair][iContact - 1]->t_;
				double current_t = contact_.GetKeyContacts()[iPair][iContact]->t_;
				double gap = center_minimal_gap_[iPair][iContact - 1];
				_constraint_values.push_back(current_t - previous_t - gap);
			}
		}
	}
	//else
	//{
	//	for (int iPair = 0; iPair < key_contact_pair_num_; ++iPair)
	//	{
	//		_constraint_values.push_back(contact_.GetKeyContacts()[iPair].back()->t_);
	//	}
	//}
}

void GeneralKeySearchInfo::RegionCannotTouchedConstraints(double& _constraint_value)
{
	double sum_intersection = 0.0;

	vector<SurfaceMesh> part_contacts;
	contact_.BuildPartContacts(part_contacts, nullptr, false);
	vector<SurfaceMeshExact> part_contacts_exact;
	for (const auto& part_contact : part_contacts)
	{
		SurfaceMeshExact tgt;
		// Clear target to be safe
		tgt.clear();

		using SrcVertexIndex = typename SurfaceMesh::Vertex_index;
		using TgtVertexIndex = typename SurfaceMeshExact::Vertex_index;
		using SrcPoint = typename Kernel::Point_3;
		using TgtPoint = typename K2::Point_3;
		const SurfaceMesh& src = part_contact;

		// Map from source vertex index -> target vertex index
		std::unordered_map<std::size_t, TgtVertexIndex> vmap;
		vmap.reserve(num_vertices(src));

		// Property maps for convenience
		auto vp_src = get(CGAL::vertex_point, src);
		auto vp_tgt = get(CGAL::vertex_point, tgt);

		// 1) Add all vertices to target
		for (auto v : src.vertices()) {
			SrcPoint p_src = get(vp_src, v);

			// Construct target point from source coordinates.
			// Assumes TgtPoint is constructible from three coordinates.
			TgtPoint p_tgt(p_src.x(), p_src.y(), p_src.z());

			TgtVertexIndex v_new = tgt.add_vertex(p_tgt);
			vmap[static_cast<std::size_t>(v)] = v_new;
		}

		// 2) For each face, collect target vertex descriptors in order, then create triangles
		for (auto f : src.faces()) {
			std::vector<TgtVertexIndex> face_vs;
			face_vs.reserve(8);

			for (auto hv : CGAL::vertices_around_face(src.halfedge(f), src)) {
				std::size_t src_idx = static_cast<std::size_t>(hv);
				auto it = vmap.find(src_idx);
				if (it == vmap.end()) { face_vs.clear(); break; } // missing vertex -> invalid face
				face_vs.push_back(it->second);
			}

			if (face_vs.size() < 3) continue; // skip degenerate

			// If triangle already, add directly
			if (face_vs.size() == 3) {
				auto fd = tgt.add_face(face_vs[0], face_vs[1], face_vs[2]);
				(void)fd; // ignore return; add_face may return null_face on failure
				continue;
			}

			// Triangulate polygon with a fan around vertex 0
			// (v0, v1, v2), (v0, v2, v3), ...
			for (std::size_t i = 1; i + 1 < face_vs.size(); ++i) {
				auto a = face_vs[0];
				auto b = face_vs[i];
				auto c = face_vs[i + 1];

				// Optional: skip degenerate triangles where two descriptors are equal
				if (a == b || b == c || a == c) continue;

				auto fd = tgt.add_face(a, b, c);
				(void)fd;
			}
		}
		part_contacts_exact.push_back(tgt);
	}

	if (1)
	{
		for (const auto& part_contact_exact : part_contacts_exact)
		{
			// compute intersection polylines between part_contact_exact and region_cannot_touched_
			std::vector<std::vector<K2::Point_3>> polylines;
			CGAL::Polygon_mesh_processing::surface_intersection(
				part_contact_exact,
				region_cannot_touched_,
				std::back_inserter(polylines)
			);
			// accumulate length of intersection polylines
			for (const auto& polyline : polylines)
			{
				for (size_t i = 1; i < polyline.size(); ++i)
				{
					sum_intersection += std::sqrt(CGAL::squared_distance(polyline[i - 1], polyline[i]));
				}
			}
		}
	}
	else if (0)
	{
		vector<vector<const ContactModel::KeyContact*>> key_contacts = contact_.GetKeyContacts();
		for (size_t iPair = 0; iPair < key_contacts.size(); iPair++)
		{
			for (int iContact = 0; iContact < key_contacts[iPair].size(); iContact++)
			{
				const ContactModel::KeyContact* current_contact = key_contacts[iPair][iContact];
				const vector<Eigen::Vector3d>& corners = current_contact->corners_;

				// build a cgal surface mesh for the contact square
				SurfaceMeshExact contact_square;
				vertex_descriptor_exact v0 = contact_square.add_vertex(K2::Point_3(corners[0][0], corners[0][1], corners[0][2]));
				vertex_descriptor_exact v1 = contact_square.add_vertex(K2::Point_3(corners[1][0], corners[1][1], corners[1][2]));
				vertex_descriptor_exact v2 = contact_square.add_vertex(K2::Point_3(corners[2][0], corners[2][1], corners[2][2]));
				vertex_descriptor_exact v3 = contact_square.add_vertex(K2::Point_3(corners[3][0], corners[3][1], corners[3][2]));
				face_descriptor_exact f = contact_square.add_face(v0, v1, v2);
				face_descriptor_exact f2 = contact_square.add_face(v0, v2, v3);

				// compute intersection polylines between contact_square and region_cannot_touched_
				std::vector<std::vector<K2::Point_3>> polylines;
				CGAL::Polygon_mesh_processing::surface_intersection(
					contact_square,
					region_cannot_touched_,
					std::back_inserter(polylines)
				);

				// accumulate length of intersection polylines
				for (const auto& polyline : polylines)
				{
					for (size_t i = 1; i < polyline.size(); ++i)
					{
						sum_intersection += std::sqrt(CGAL::squared_distance(polyline[i - 1], polyline[i]));
					}
				}
			}

		}
	}

	_constraint_value = sum_intersection;
}

void GeneralKeySearchInfo::GetInitialX(Eigen::VectorXd& _x) const
{
	_x.setZero(parameter_num_);

	int count_index = 0;
	// junction points
	const vector<ContactModel::JunctionPoint>* junction_points = initial_contact_->GetJunctionPoints();
	for (int iJunction = 0; iJunction < junction_num_; ++iJunction)
	{
		_x(count_index) = junction_points->at(iJunction).u_;
		count_index++;
		_x(count_index) = junction_points->at(iJunction).v_;
		count_index++;
		_x(count_index) = junction_points->at(iJunction).w_;
		count_index++;
	}

	// key contacts
	if (center_order_built_in_ == false)
	{
		vector<vector<const ContactModel::KeyContact*>> key_contacts = initial_contact_->GetKeyContacts();
		for (int iPair = 0; iPair < key_contact_pair_num_; ++iPair)
		{
			for (int iContact = 0; iContact < each_pair_contact_num_[iPair]; ++iContact)
			{
				_x(count_index) = key_contacts[iPair][iContact]->t_;
				count_index++;
				_x(count_index) = key_contacts[iPair][iContact]->offset_up_down_;
				count_index++;
				_x(count_index) = key_contacts[iPair][iContact]->l_forward_;
				count_index++;
				_x(count_index) = key_contacts[iPair][iContact]->l_back_;
				count_index++;
				_x(count_index) = key_contacts[iPair][iContact]->angle_;
				count_index++;
			}
		}
	}
	else
	{
		vector<vector<const ContactModel::KeyContact*>> key_contacts = initial_contact_->GetKeyContacts();
		for (int iPair = 0; iPair < key_contact_pair_num_; ++iPair)
		{
			// compute t values with center order constraints satisfied
			vector<double> center_t_values;
			center_t_values.reserve(each_pair_contact_num_[iPair]);
			for (int iContact = 0; iContact < each_pair_contact_num_[iPair]; ++iContact)
			{
				center_t_values.push_back(key_contacts[iPair][iContact]->t_);
			}
			vector<double> t_values;
			t_values.resize(each_pair_contact_num_[iPair]);
			t_values[0] = center_t_values[0];
			for (int iContact = 1; iContact < each_pair_contact_num_[iPair]; ++iContact)
			{
				double minimal_gap = center_minimal_gap_[iPair][iContact - 1];
				t_values[iContact] = center_t_values[iContact] - center_t_values[iContact - 1] - minimal_gap;
			}


			// set parameters
			for (int iContact = 0; iContact < each_pair_contact_num_[iPair]; ++iContact)
			{
				_x(count_index) = t_values[iContact];
				count_index++;
				_x(count_index) = key_contacts[iPair][iContact]->offset_up_down_;
				count_index++;
				_x(count_index) = key_contacts[iPair][iContact]->l_forward_;
				count_index++;
				_x(count_index) = key_contacts[iPair][iContact]->l_back_;
				count_index++;
				_x(count_index) = key_contacts[iPair][iContact]->angle_;
				count_index++;
			}
		}

	}

}

void GeneralKeySearchInfo::GetBoxConstraints_Upper(vector<double>& _upper)
{
	_upper.clear();
	_upper.reserve(parameter_num_);
	const int upper_id = 1;
	// junction points
	for (int iJunction = 0; iJunction < junction_num_; ++iJunction)
	{
		_upper.push_back(box_constraints_[0][upper_id]);// u
		_upper.push_back(box_constraints_[1][upper_id]);// v
		_upper.push_back(box_constraints_[2][upper_id]);// w
	}
	// key contacts
	for (int iPair = 0; iPair < key_contact_pair_num_; ++iPair)
	{
		for (int iContact = 0; iContact < each_pair_contact_num_[iPair]; ++iContact)
		{
			_upper.push_back(box_constraints_[3][upper_id]);//t
			_upper.push_back(box_constraints_[4][upper_id]);//offset_up_down_
			_upper.push_back(box_constraints_[5][upper_id]);// l_forward_
			_upper.push_back(box_constraints_[6][upper_id]);// l_back_
			_upper.push_back(box_constraints_[7][upper_id]);// angle_
		}
	}
	assert(_upper.size() == parameter_num_);
}

void GeneralKeySearchInfo::GetBoxConstraints_Lower(vector<double>& _lower)
{
	_lower.clear();
	_lower.reserve(parameter_num_);
	const int lower_id = 0;
	// junction points
	for (int iJunction = 0; iJunction < junction_num_; ++iJunction)
	{
		_lower.push_back(box_constraints_[0][lower_id]);// u
		_lower.push_back(box_constraints_[1][lower_id]);// v
		_lower.push_back(box_constraints_[2][lower_id]);// w
	}
	// key contacts
	for (int iPair = 0; iPair < key_contact_pair_num_; ++iPair)
	{
		for (int iContact = 0; iContact < each_pair_contact_num_[iPair]; ++iContact)
		{
			_lower.push_back(box_constraints_[3][lower_id]);//t
			_lower.push_back(box_constraints_[4][lower_id]);//offset_up_down_
			_lower.push_back(box_constraints_[5][lower_id]);// l_forward_
			_lower.push_back(box_constraints_[6][lower_id]);// l_back_
			_lower.push_back(box_constraints_[7][lower_id]);// angle_
		}
	}
	assert(_lower.size() == parameter_num_);
}
