#include "SpacePartition.h"
#include <set>
#include <iostream>
#include <igl/parallel_for.h>
#include <chrono>
using std::cout;
using std::endl;
using std::set;
SpacePartition::SpacePartition(const OpenPolyMesh& _mesh, int _part_num, const std::vector<Eigen::Vector3d>& _part_velocity)
{
	mesh_ = new OpenPolyMesh(_mesh);
	part_num_ = _part_num;
	part_velocity_ = &_part_velocity;
	// initialize relative velocity
	relative_velocity_.resize(part_num_);
	for (int i = 0; i < part_num_; ++i)
	{
		relative_velocity_[i].resize(part_num_, Eigen::Vector3d::Zero());
	}

	ComputeRelativeVelocity();
}

SpacePartition::~SpacePartition()
{
	if (mesh_ != nullptr)
		delete mesh_;
}

void SpacePartition::ComputePartitioning_DefaultNormal(const Eigen::Vector3d& _plane_center, bool _accurate, RenderElements* _render)
{
	normal_ = relative_velocity_; // initialize normal with relative velocity
	vertex_in_space_ids_.clear();
	face_in_space_ids_.clear();

	// set a timer to record time
	auto time0 = std::chrono::high_resolution_clock::now();

	// for each vertex, check which part it belongs to
	vector<vector<int>> vertex_in_possible_space_ids;
	if (1) // parallel mode
	{
		vertex_in_possible_space_ids.resize(mesh_->n_vertices());
		igl::parallel_for(mesh_->n_vertices(), [&](int i) {
			const auto& vertex_pos = mesh_->point(mesh_->vertex_handle(i));
			Eigen::Vector3d vertex_pos_eigen(vertex_pos[0], vertex_pos[1], vertex_pos[2]);
			vertex_in_possible_space_ids[i] = VertexInWhichSpace(vertex_pos_eigen, _plane_center, _accurate);
		});
	}
	else
	{
		vertex_in_possible_space_ids.reserve(mesh_->n_vertices());
		for (auto v_it = mesh_->vertices_begin(); v_it != mesh_->vertices_end(); ++v_it)
		{
			const auto& vertex_pos = mesh_->point(*v_it);
			Eigen::Vector3d vertex_pos_eigen(vertex_pos[0], vertex_pos[1], vertex_pos[2]);

			vector<int> space_id = VertexInWhichSpace(vertex_pos_eigen, _plane_center, _accurate);
			//vertex_in_space_ids_.push_back(space_id); // store the vertex's space id
			vertex_in_possible_space_ids.push_back(space_id);
		}
	}
	auto time1 = std::chrono::high_resolution_clock::now();

	// for each face, check which part it belongs to
	face_in_space_ids_.resize(mesh_->n_faces());
	vertex_in_space_ids_.resize(mesh_->n_vertices());
	if (!_accurate)
	{
		for (int i = 0; i < mesh_->n_vertices(); ++i)
		{
			vertex_in_space_ids_[i] = vertex_in_possible_space_ids[i][0];
		}

		if (1) // parallel mode
		{
			const int num_faces = mesh_->n_faces();
			// Pre-allocate the result vector for thread-safe writing

			igl::parallel_for(num_faces, [&](const int i) {
				// Get the face handle for the current index
				const OpenMesh::FaceHandle& fh = mesh_->face_handle(i);
				
				std::vector<int> face_space_ids;
				for (auto fv_it = mesh_->cfv_ccwiter(fh); fv_it.is_valid(); ++fv_it) {
					int vertex_id = (*fv_it).idx();
					int space_id = vertex_in_space_ids_[vertex_id];

					// This internal loop is local to each thread, so std::find and push_back
					// on the local `face_space_ids` vector are thread-safe.
					if (std::find(face_space_ids.begin(), face_space_ids.end(), space_id) == face_space_ids.end()) {
						face_space_ids.push_back(space_id);
					}
				}
				// Write the result to the pre-allocated vector at a unique, thread-safe location
				face_in_space_ids_[i] = face_space_ids;
				});
		}
		else
		{
			for (auto f_it = mesh_->faces_begin(); f_it != mesh_->faces_end(); ++f_it)
			{
				vector<int> face_space_ids;
				for (auto fv_it = mesh_->cfv_ccwiter(*f_it); fv_it.is_valid(); ++fv_it)
				{
					int vertex_id = (*fv_it).idx();
					vertex_in_space_ids_[vertex_id] = vertex_in_possible_space_ids[vertex_id][0];

					int space_id = vertex_in_space_ids_[vertex_id];
					if (std::find(face_space_ids.begin(), face_space_ids.end(), space_id) == face_space_ids.end())
					{
						face_space_ids.push_back(space_id);
					}
				}
				face_in_space_ids_.push_back(face_space_ids);
			}
		}
	}
	else
	{
		for (auto f_it = mesh_->faces_begin(); f_it != mesh_->faces_end(); ++f_it)
		{
			//decide a unique space id for a face
			int face_space_id = -1;
			for (auto fv_it = mesh_->cfv_ccwiter(*f_it); fv_it.is_valid(); ++fv_it)
			{
				int vertex_id = (*fv_it).idx();

				if (vertex_in_possible_space_ids[vertex_id].size() == 1)
				{
					face_space_id = vertex_in_possible_space_ids[vertex_id][0];
					break; // because of the accurate mode, each vertex can only belong to one space, so just pick the first one
				}
			}

			if (face_space_id == -1) // all vertices are in multiple spaces, we have to randomly pick one space id
			{
				// we calculate the two adjacent edge lengths for each vertex, and pick the vertex with the longest adjacent edge lengths
				double max_adjacent_edge_length = -1;
				int vertex_id = -1;
				for (auto fh_it = mesh_->cfh_ccwiter(*f_it); fh_it.is_valid(); ++fh_it)
				{
					auto vertex = (*fh_it).to();
					auto previous_vertex = mesh_->from_vertex_handle(*fh_it);
					auto next_halfedge = mesh_->next_halfedge_handle(*fh_it);
					auto next_vertex = next_halfedge.to();
					const auto& vertex_pos = mesh_->point(vertex);
					const auto& previous_vertex_pos = mesh_->point(previous_vertex);
					const auto& next_vertex_pos = mesh_->point(next_vertex);
					Eigen::Vector3d vertex_pos_eigen(vertex_pos[0], vertex_pos[1], vertex_pos[2]);
					Eigen::Vector3d previous_vertex_pos_eigen(previous_vertex_pos[0], previous_vertex_pos[1], previous_vertex_pos[2]);
					Eigen::Vector3d next_vertex_pos_eigen(next_vertex_pos[0], next_vertex_pos[1], next_vertex_pos[2]);

					double adjacent_edge_length = (vertex_pos_eigen - previous_vertex_pos_eigen).norm() + (vertex_pos_eigen - next_vertex_pos_eigen).norm();
					if (adjacent_edge_length > max_adjacent_edge_length)
					{
						max_adjacent_edge_length = adjacent_edge_length;
						vertex_id = vertex.idx();
					}
				}


				//int vertex_id = (*mesh_->cfv_ccwiter(*f_it)).idx();// this is the first vertex of the face
				face_space_id = vertex_in_possible_space_ids[vertex_id][0];
				//cout << endl;
				//cout << "@@@@@@@@@@@@@@@@!!!!!!!!!!!!!!!!@@@@@@@@@@@@@@@@@@@@@@@@@@WARNING@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@::SpacePartition::ComputePartitioning_DefaultNormal: all vertices in face " << f_it->idx() << " are in multiple spaces, randomly pick space id " << face_space_id << " from vertex " << vertex_id << endl;
				//if (_render)
				//{
				//	// add the face center point to render
				//	Eigen::Vector3d face_center(0, 0, 0);
				//	int vertex_count = 0;
				//	for (auto fv_it = mesh_->cfv_ccwiter(*f_it); fv_it.is_valid(); ++fv_it)
				//	{
				//		const auto& vertex_pos = mesh_->point(*fv_it);
				//		Eigen::Vector3d vertex_pos_eigen(vertex_pos[0], vertex_pos[1], vertex_pos[2]);
				//		face_center += vertex_pos_eigen;
				//		++vertex_count;
				//	}
				//	face_center /= vertex_count;
				//	_render->AddPoint(face_center, Eigen::Vector3d(1, 0, 1));
				//}
			}

			face_in_space_ids_[f_it->idx()] = vector<int>{face_space_id};

			// set all vertices' space id to the face space id
			for (auto fv_it = mesh_->cfv_ccwiter(*f_it); fv_it.is_valid(); ++fv_it)
			{
				int vertex_id = (*fv_it).idx();
				vertex_in_space_ids_[vertex_id] = face_space_id;
			}
		}
	}

	auto time2 = std::chrono::high_resolution_clock::now();

	std::chrono::duration<double> elapsed0 = time1 - time0;
	std::cout << "Elapsed time0: " << elapsed0.count() << " seconds\n";

	std::chrono::duration<double> elapsed1 = time2 - time1;
	std::cout << "Elapsed time1: " << elapsed1.count() << " seconds\n";

	//// this is to debug face_in_space_ids
	//// find out the space id numbers and print out, not print repeated space ids
	//set<int> space_id_set;
	//for (int iFaceMeshlist = 0; iFaceMeshlist < face_in_space_ids_.size(); ++iFaceMeshlist)
	//{
	//	for (int iSpace = 0; iSpace < face_in_space_ids_[iFaceMeshlist].size(); ++iSpace)
	//	{
	//		space_id_set.insert(face_in_space_ids_[iFaceMeshlist][iSpace]);
	//	}
	//}
	//cout << "space_id_set: ";
	//for (const int space_id : space_id_set)
	//{
	//	cout << space_id << " ";
	//}
	//cout << endl;
}

void SpacePartition::ComputeRelativeVelocity()
{
	for (int i = 0; i < part_num_; ++i)
	{
		for (int j = 0; j < part_num_; ++j)
		{
			if (i != j)
			{
				relative_velocity_[i][j] = (*part_velocity_)[j] - (*part_velocity_)[i];
			}
			else
			{
				relative_velocity_[i][j] = Eigen::Vector3d::Zero();
			}
		}
	}
}

vector<int> SpacePartition::VertexInWhichSpace(const Eigen::Vector3d& vertex_pos, const Eigen::Vector3d& _plane_center, bool _accurate) const
{
	vector<vector<bool>> vertex_in_halfspaces(part_num_, vector<bool>(part_num_, false));// corresponding to normal
	Eigen::Vector3d vertex_direction = vertex_pos - _plane_center;

	vector<int> output;

	// vertecx in halfspaces if the vertex direction is in the opposite direction of the normal
	for (int i = 0; i < part_num_; ++i)
	{
		for (int j = 0; j < part_num_; ++j)
		{
			if (i != j)
			{
				const Eigen::Vector3d& normal = normal_[i][j];
				if (vertex_direction.dot(normal) < 1e-5) // vertex is in the halfspace
				{
					vertex_in_halfspaces[i][j] = true;
				}				
			}
			else
			{
				vertex_in_halfspaces[i][j] = true; // same part, set as true
			}
		}

		if (std::all_of(vertex_in_halfspaces[i].begin(), vertex_in_halfspaces[i].end(), [](bool v) { return v; }))
		{
			if (_accurate)
			{
				output.push_back(i); // vertex is in part i
			}
			else
			{
				return vector<int>{i}; // vertex is in part i
			}
		}

	}

	//cout << "!!!!!!!!!!!!!!!!!ERROR::SpacePartition::VertexInWhichSpace!!!!!!!!!!!!!!: vertex is not in any part!" << endl;
	return output; // vertex is not in any part
}
