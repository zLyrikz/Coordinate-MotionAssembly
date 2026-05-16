#include "ShellAssembly.h"
#include "Utility/HelpFunc.h"
#include <igl/copyleft/cgal/mesh_boolean.h>
#include <igl/per_vertex_normals.h>
#include <igl/embree/EmbreeIntersector.h>

using std::cout;
using std::endl;
ShellAssembly::ShellAssembly(BaseSurface* _base_surface)
{
	SetBaseSurface(_base_surface);

}

ShellAssembly::ShellAssembly()
{
	base_surface_ = nullptr;
}

ShellAssembly::~ShellAssembly()
{
}

void ShellAssembly::Clear()
{
	parts_faces_.clear();
	part_blocks_.clear();
	edge_info_.clear();
	face2part_map_.clear();
	parts_edges_.clear();
	base_surface_ = nullptr;
}

void ShellAssembly::SetParts(const std::vector<std::vector<int>>& _parts_faces, RenderElements* _render)
{
	parts_faces_ = _parts_faces;

	part_blocks_.clear();
	part_blocks_.reserve(_parts_faces.size());
	const OpenPolyMesh& base_surface = *base_surface_->GetBaseSurface();

	//===================================================================================================
	// compute topology info
	//===================================================================================================

	// for each part, find all the faces in basemesh

	for (int iPart = 0; iPart < _parts_faces.size(); ++iPart)
	{
		std::vector<OpenMesh::FaceHandle> part_faces_handles(_parts_faces[iPart].size());
		for (int iFace = 0; iFace < _parts_faces[iPart].size(); ++iFace)
		{
			part_faces_handles[iFace] = base_surface.face_handle(_parts_faces[iPart][iFace]);
		}
		PartBlocks part_blocks;
		part_blocks.SetPartID(iPart);
		part_blocks.SetBlocksTop(part_faces_handles);

		part_blocks_.push_back(part_blocks);
	}

	// for each part, find all the vertices in basemesh
	for (int iPart = 0; iPart < _parts_faces.size(); ++iPart)
	{
		const std::vector<OpenMesh::FaceHandle>& blocks_top = *part_blocks_[iPart].GetBlocksTop();
		vector<vector<int>> faces(blocks_top.size());// local vertex index 
		std::unordered_map<int, int> global2local_vertex_id_;// global vertex id -> local vertex id

		std::vector<OpenMesh::VertexHandle> blocks_top_vertices;
		std::vector<int> is_vertex_in(base_surface.n_vertices(), -1);// if vertex in, record the local index of the vertex in blocks_top_vertices, otherwise -1
		for (int iFace = 0; iFace < blocks_top.size(); ++iFace)
		{
			const auto& face = blocks_top[iFace];
			for (auto fv_it = base_surface.cfv_ccwiter(face); fv_it.is_valid(); ++fv_it)
			{
				if (is_vertex_in[(*fv_it).idx()] == -1)
				{
					is_vertex_in[(*fv_it).idx()] = blocks_top_vertices.size();
					global2local_vertex_id_[(*fv_it).idx()] = is_vertex_in[(*fv_it).idx()];// global vertex id -> local vertex id

					blocks_top_vertices.push_back(*fv_it);
				}

				faces[iFace].push_back(is_vertex_in[(*fv_it).idx()]);
			}
		}

		part_blocks_[iPart].SetBlocksTopVertex(blocks_top_vertices);
		part_blocks_[iPart].SetFacesLocalIndex(faces);
		part_blocks_[iPart].SetGlobal2LocalVertexID(global2local_vertex_id_);
	}

	// compute face2part_map_
	face2part_map_.clear();
	face2part_map_.resize(base_surface.n_faces(), -1);
	for (int iPart = 0; iPart < _parts_faces.size(); ++iPart)
	{
		for (int iFace = 0; iFace < _parts_faces[iPart].size(); ++iFace)
		{
			face2part_map_[_parts_faces[iPart][iFace]] = iPart;
		}
	}


	ComputeEdgeContactInfo(_parts_faces);

	// compute vertex info of each part
	for (int iPart = 0; iPart < part_blocks_.size(); ++iPart)
	{
		const auto& blocks_top_vertices = *part_blocks_[iPart].GetBlocksTopVertex();

		std::vector<PartBlocks::VertexInfo> blocks_top_vertices_info(blocks_top_vertices.size());
		for (int iVertex = 0; iVertex < blocks_top_vertices.size(); ++iVertex)
		{
			const auto& vertex = blocks_top_vertices[iVertex];

			blocks_top_vertices_info[iVertex].is_boundary_ = false;
			// check all the edges surrounding this vertex
			// if some edge is in the part and is CONTACT_EDGE or BASE_BOUNDARY, then the vertex is on part boundary
			if (1)
			{
				vector<OpenMesh::HalfedgeHandle> adjacent_edge;// record two adjacent_edge, when the vertex is on part boundary
				for (const auto& iterEdge : base_surface.ve_range(vertex))
				{
					const EdgeInfo& edge_info = edge_info_[iterEdge.idx()];

					bool edge_on_part_boundary = false;
					if (edge_info.state_ == CONTACT_EDGE)
					{
						if (edge_info.part1_id_ == iPart || edge_info.part2_id_ == iPart)
						{
							edge_on_part_boundary = true;
						}
					}
					else if (edge_info.state_ == BASE_BOUNDARY)
					{
						if (edge_info.part1_id_ == iPart || edge_info.part2_id_ == iPart)
						{
							edge_on_part_boundary = true;
						}
					}

					if (edge_on_part_boundary)
					{
						blocks_top_vertices_info[iVertex].is_boundary_ = true;

						assert(edge_info.part1_id_ != iPart || edge_info.part2_id_ != iPart);
						if (edge_info.part1_id_ == iPart)
						{
							adjacent_edge.push_back(edge_info.halfedge1_);
						}
						else
						{
							assert(edge_info.part2_id_ == iPart);
							adjacent_edge.push_back(edge_info.halfedge2_);
						}

					}

				}

				if (blocks_top_vertices_info[iVertex].is_boundary_ == true)
				{
					assert(adjacent_edge.size() == 2);

					if (adjacent_edge.size() != 2)
					{
						cout << "!!!!!!!!!!!!!!!!!!ERROR !!!!!!!!!!!!!!!!!!!!!! ShellAssembly::SetParts: adjacent_edge.size() != 2" << endl;
						// visualize the edge
						if (_render != nullptr)
						{
							for (int iEdge = 0; iEdge < adjacent_edge.size(); ++iEdge)
							{
								Eigen::Vector3d p0(base_surface.point(base_surface.from_vertex_handle(adjacent_edge[iEdge]))[0],
									base_surface.point(base_surface.from_vertex_handle(adjacent_edge[iEdge]))[1],
									base_surface.point(base_surface.from_vertex_handle(adjacent_edge[iEdge]))[2]);
								Eigen::Vector3d p1(base_surface.point(base_surface.to_vertex_handle(adjacent_edge[iEdge]))[0],
									base_surface.point(base_surface.to_vertex_handle(adjacent_edge[iEdge]))[1],
									base_surface.point(base_surface.to_vertex_handle(adjacent_edge[iEdge]))[2]);
								_render->AddEdge(p0, p1, Eigen::Vector3d(1, 0, 0));
							}
						}
					}

					blocks_top_vertices_info[iVertex].halfedge0_ = adjacent_edge[0];
					blocks_top_vertices_info[iVertex].halfedge1_ = adjacent_edge[1];
				}
			}
			else if (0)
			{
				// previous version

				//vector<OpenMesh::EdgeHandle> adjacent_edge;// record two adjacent_edge, when the vertex is on part boundary
				//vector<OpenMesh::FaceHandle> edge_face;// adjacent face of the edge in adjacent_edge
				//for (const auto& iterEdge : base_surface.ve_range(vertex))
				//{
				//	const EdgeInfo& edge_info = edge_info_[iterEdge.idx()];

				//	bool edge_on_part_boundary = false;
				//	if (edge_info.state_ == CONTACT_EDGE)
				//	{
				//		if (edge_info.part1_id_ == iPart || edge_info.part2_id_ == iPart)
				//		{
				//			edge_on_part_boundary = true;
				//		}
				//	}
				//	else if (edge_info.state_ == BASE_BOUNDARY)
				//	{
				//		if (edge_info.part1_id_ == iPart || edge_info.part2_id_ == iPart)
				//		{
				//			edge_on_part_boundary = true;
				//		}
				//	}

				//	if (edge_on_part_boundary)
				//	{
				//		blocks_top_vertices_info[iVertex].is_boundary_ = true;
				//		adjacent_edge.push_back(iterEdge);

				//		assert(edge_info.part1_id_ != iPart || edge_info.part2_id_ != iPart);
				//		if (edge_info.part1_id_ == iPart)
				//		{
				//			edge_face.push_back(base_surface.face_handle(edge_info.halfedge1_));
				//		}
				//		else
				//		{
				//			assert(edge_info.part2_id_ == iPart);
				//			edge_face.push_back(base_surface.face_handle(edge_info.halfedge2_));
				//		}

				//	}

				//}

				//if (blocks_top_vertices_info[iVertex].is_boundary_ == true)
				//{
				//	assert(adjacent_edge.size() == 2);

				//	blocks_top_vertices_info[iVertex].edge0_ = adjacent_edge[0];
				//	blocks_top_vertices_info[iVertex].edge1_ = adjacent_edge[1];

				//	blocks_top_vertices_info[iVertex].face0_ = edge_face[0];
				//	blocks_top_vertices_info[iVertex].face1_ = edge_face[1];

				//}
			}
		}

		part_blocks_[iPart].SetBlocksTopVerticesInfo(blocks_top_vertices_info);
		part_blocks_[iPart].ComputeBoundaryEdges(base_surface);
		//part_blocks_[iPart].ComputeHalfedge2BoundaryMap();
	}

	// compute parts_edges_ by using edge_info_
	parts_edges_.clear();
	parts_edges_.resize(part_blocks_.size());
	for (int iEdge = 0; iEdge < edge_info_.size(); ++iEdge)
	{
		const EdgeInfo& edge_info = edge_info_[iEdge];

		if (edge_info.part1_id_ >= 0 && edge_info.part1_id_ < part_blocks_.size())
		{
			parts_edges_[edge_info.part1_id_].push_back(iEdge);
		}
		if (edge_info.part2_id_ >= 0 && edge_info.part2_id_ < part_blocks_.size())
		{
			parts_edges_[edge_info.part2_id_].push_back(iEdge);
		}
	}


}

void ShellAssembly::ComputePartGeometry_Center(const Eigen::Vector3d& _center, bool _crop_collision, RenderElements& _render, bool _log_info)
{
	const OpenPolyMesh& base_surface = *base_surface_->GetBaseSurface();

	for (int iPart = 0; iPart < part_blocks_.size(); ++iPart)
	{
		const auto& blocks_top = *part_blocks_[iPart].GetBlocksTop();
		const auto& blocks_top_vertices = *part_blocks_[iPart].GetBlocksTopVertex();// the top vertex handle in the base_surface
		const auto& blocks_top_vertices_info = *part_blocks_[iPart].GetBlocksTopVerticesInfo();

		OpenPolyMesh part;// shell
		// ==============================================================================================================
		// 0. add base mesh vertices
		// ==================================================================================================================================
		vector<OpenMesh::VertexHandle> part_top_vertices(blocks_top_vertices.size());// the top vertex handle in the part mesh
		for (int iVertex = 0; iVertex < blocks_top_vertices.size(); ++iVertex)
		{
			part_top_vertices[iVertex] = part.add_vertex(base_surface.point(blocks_top_vertices[iVertex]));
		}


		// ==============================================================================================================
		// 2. add top faces
		// ==============================================================================================================
		const vector<vector<int>>& faces_local = *part_blocks_[iPart].GetFacesLocalIndex();
		// top faces
		for (int iFace = 0; iFace < faces_local.size(); ++iFace)
		{
			const auto& face = faces_local[iFace];
			vector<OpenMesh::VertexHandle> face_v_handles;
			for (int iVertex = 0; iVertex < face.size(); ++iVertex)
			{
				face_v_handles.push_back(part_top_vertices[face[iVertex]]);
			}
			part.add_face(face_v_handles);
		}

		// ==============================================================================================================
		// 3. for edge on boundary, add side faces for the edge
		// WARNING, we do not add BOUNDARY_EDGE here, because the base surface is open, the boundary edge is not well arranged on a plane
		// ==============================================================================================================
		OpenMesh::VertexHandle center_handle = part.add_vertex(OpenPolyMesh::Point(_center[0], _center[1], _center[2]));// add the center point of the part, for making sure the side faces are all face with correct orientation
		for (int iNeighbor = 0; iNeighbor < part_blocks_.size(); ++iNeighbor)
		{
			if (iNeighbor != iPart)
			{
				std::vector<OpenMesh::HalfedgeHandle> contact_edges;
				ComputeContactEdges(iNeighbor, iPart, contact_edges);// put iNeighbor first, so the halfedge is in iNeighbor part, which is the good orientation we want
				if (contact_edges.size() > 0) // there are contact edges between the two parts
				{
					if (iNeighbor == 0 && iPart == 2)
					{
						for (int iEdge = 0; iEdge < contact_edges.size(); ++iEdge)
						{
							// add edge to render
							OpenMesh::HalfedgeHandle heh = contact_edges[iEdge];
							OpenMesh::VertexHandle vh_from = base_surface.from_vertex_handle(heh);
							OpenMesh::VertexHandle vh_to = base_surface.to_vertex_handle(heh);

							Eigen::Vector3d p0(base_surface.point(vh_from)[0], base_surface.point(vh_from)[1], base_surface.point(vh_from)[2]);
							Eigen::Vector3d p1(base_surface.point(vh_to)[0], base_surface.point(vh_to)[1], base_surface.point(vh_to)[2]);
							//_render.AddEdge(p0, p1, Eigen::Vector3d(0, 1, 0));
						}
					}

					// add one polygonal face: 
					// contact_edges, line: contact_edges to center, line: center to contact_edges
					vector<OpenMesh::VertexHandle> side_face_vhandles;
					for (int iEdge = 0; iEdge < contact_edges.size(); ++iEdge)
					{
						OpenMesh::HalfedgeHandle heh = contact_edges[iEdge];
						OpenMesh::VertexHandle vh_from = base_surface.from_vertex_handle(heh);
						OpenMesh::VertexHandle vh_to = base_surface.to_vertex_handle(heh);
						int local_id_from = part_blocks_[iPart].GetGlobal2LocalVertexID(vh_from.idx());
						int local_id_to = part_blocks_[iPart].GetGlobal2LocalVertexID(vh_to.idx());
						side_face_vhandles.push_back(part_top_vertices[local_id_from]);
						if (iEdge == contact_edges.size() - 1)
						{
							side_face_vhandles.push_back(part_top_vertices[local_id_to]);
						}
					}
					side_face_vhandles.push_back(center_handle);

					part.add_face(side_face_vhandles);
				}
			}
		}


		part_blocks_[iPart].SetPartShellMesh(part);
	}

	// =====================================================================================================================
	// resolve possible collision by crop the intersection of two parts
	// =====================================================================================================================

	if (_crop_collision)
	{
		// convert to eigen type
		vector<MatrixXd> parts_vertices(part_blocks_.size());
		vector<MatrixXi> parts_faces(part_blocks_.size());
		for (int iPart = 0; iPart < part_blocks_.size(); ++iPart)
		{
			OpenPolyMesh part = *part_blocks_[iPart].GetPartShellMesh();
			part.triangulate();
			PolyMesh2Matrix(part, parts_vertices[iPart], parts_faces[iPart]);
		}

		for (int iPart = 0; iPart < part_blocks_.size(); ++iPart)
		{
			MatrixXd v_i = parts_vertices[iPart];
			MatrixXi f_i = parts_faces[iPart];
			// crop the intersection of two parts
			for (int jPart = 0; jPart < part_blocks_.size(); ++jPart)
			{
				if (jPart != iPart)
				{
					MatrixXd v_i_croped;
					MatrixXi f_i_croped;
					Eigen::VectorXi J;
					igl::copyleft::cgal::mesh_boolean(v_i, f_i, parts_vertices[jPart], parts_faces[jPart], igl::MESH_BOOLEAN_TYPE_MINUS, v_i_croped, f_i_croped, J);
					// update the part mesh
					v_i = v_i_croped;
					f_i = f_i_croped;
				}
			}
			OpenPolyMesh new_part_i;
			Matrix2PolyMesh(new_part_i, v_i, f_i);

			part_blocks_[iPart].SetPartShellMesh(new_part_i);
		}
	}

}

bool ShellAssembly::ComputePartGeometry(double _offset_distance, bool _crop_collision, RenderElements& _render, bool _log_info, int _offset_control, Eigen::Vector3d* _offset_boundary_toward)
{
	if (0)
	{
		return ComputePartGeometry_Intersect(_offset_distance, _crop_collision, _render);
	}
	else
	{
		return ComputePartGeometry_Cut(_offset_distance, _crop_collision, _render, _log_info, _offset_control, _offset_boundary_toward);
	}

	return false;
}

void ShellAssembly::GetPartGeometry(std::vector<OpenPolyMesh>& _part_geometry)
{
	_part_geometry.resize(part_blocks_.size());
	for (int iPart = 0; iPart < part_blocks_.size(); ++iPart)
	{
		_part_geometry[iPart] = *part_blocks_[iPart].GetPartShellMesh();
	}
}

void ShellAssembly::ComputePartTopSurface(std::vector<OpenPolyMesh>& _part_top_surfaces) const
{
	// from the part faces and the base mesh, extract the part top surface as a polygonal mesh
	_part_top_surfaces.resize(part_blocks_.size());
	const OpenPolyMesh& base_surface = *base_surface_->GetBaseSurface();
	for (int iPart = 0; iPart < part_blocks_.size(); ++iPart)
	{
		const auto& blocks_top = *part_blocks_[iPart].GetBlocksTop();
		const auto& blocks_top_vertices = *part_blocks_[iPart].GetBlocksTopVertex();// the top vertex handle in the base_surface
		const auto& blocks_top_vertices_info = *part_blocks_[iPart].GetBlocksTopVerticesInfo();
		OpenPolyMesh part_top_surface;
		// ==============================================================================================================
		// 0. add base mesh vertices
		// ==================================================================================================================================
		vector<OpenMesh::VertexHandle> part_top_vertices(blocks_top_vertices.size());// the top vertex handle in the part mesh
		for (int iVertex = 0; iVertex < blocks_top_vertices.size(); ++iVertex)
		{
			part_top_vertices[iVertex] = part_top_surface.add_vertex(base_surface.point(blocks_top_vertices[iVertex]));
		}
		// ==============================================================================================================
		// 1. add top faces
		// ==================================================================================================================================
		for (int iFace = 0; iFace < blocks_top.size(); ++iFace)
		{
			std::vector<OpenMesh::VertexHandle> face_vertices;
			for (auto fv_it = base_surface.cfv_ccwiter(blocks_top[iFace]); fv_it.is_valid(); ++fv_it)
			{
				int local_vertex_id = part_blocks_[iPart].GetGlobal2LocalVertexID((*fv_it).idx());
				assert(local_vertex_id != -1);
				face_vertices.push_back(part_top_vertices[local_vertex_id]);
			}
			part_top_surface.add_face(face_vertices);
		}
		_part_top_surfaces[iPart] = part_top_surface;
	}
}

void ShellAssembly::ComputeContactEdges(int _part1, int _part2, std::vector<OpenMesh::HalfedgeHandle>& _contact_edges) const
{
	// 1. find all the CONTACT_EDGE between part1 and part2
	// 2. reorder the edges to form a polyline
	_contact_edges.clear();
	if (_part1 < 0 || _part1 >= part_blocks_.size() || _part2 < 0 || _part2 >= part_blocks_.size())
	{
		cout << "ERROR: ShellAssembly::ComputeContactEdges: part id out of range!" << endl;
		return;
	}
	for (int iEdge = 0; iEdge < edge_info_.size(); ++iEdge)
	{
		const EdgeInfo& edge_info = edge_info_[iEdge];
		if (edge_info.state_ == CONTACT_EDGE)
		{
			if ((edge_info.part1_id_ == _part1 && edge_info.part2_id_ == _part2) ||
				(edge_info.part1_id_ == _part2 && edge_info.part2_id_ == _part1))
			{
				if (edge_info.part1_id_ == _part1)
				{
					_contact_edges.push_back(edge_info.halfedge1_);
				}
				else
				{
					assert(edge_info.part1_id_ == _part2);
					_contact_edges.push_back(edge_info.halfedge2_);
				}
			}
		}
	}

	// reorder the edges to form a polyline
	if (_contact_edges.size() > 1)
	{
		std::vector<OpenMesh::HalfedgeHandle> ordered_edges;
		ordered_edges.push_back(_contact_edges[0]);
		_contact_edges.erase(_contact_edges.begin());
		while (_contact_edges.size() > 0)
		{
			bool is_found = false;
			for (int iEdge = 0; iEdge < _contact_edges.size(); ++iEdge)
			{
				if (base_surface_->GetBaseSurface()->to_vertex_handle(ordered_edges.back()) == base_surface_->GetBaseSurface()->from_vertex_handle(_contact_edges[iEdge]))
				{
					ordered_edges.push_back(_contact_edges[iEdge]);
					_contact_edges.erase(_contact_edges.begin() + iEdge);
					is_found = true;
					break;
				}
				else if (base_surface_->GetBaseSurface()->from_vertex_handle(ordered_edges.front()) == base_surface_->GetBaseSurface()->to_vertex_handle(_contact_edges[iEdge]))
				{
					// add to the front
					ordered_edges.insert(ordered_edges.begin(), _contact_edges[iEdge]);
					_contact_edges.erase(_contact_edges.begin() + iEdge);
					is_found = true;
					break;
				}

			}
			if (!is_found)
			{
				cout << "WARNING: ShellAssembly::ComputeContactEdges: cannot order the contact edges to form a polyline!" << endl;
				break;
			}
		}
		_contact_edges = ordered_edges;
	}
}

double ShellAssembly::GetEdgeLength(int _edge_info_id) const
{
	if (base_surface_ != nullptr)
	{
		const OpenPolyMesh& base_surface = *base_surface_->GetBaseSurface();
		if (_edge_info_id >= 0 && _edge_info_id < edge_info_.size())
		{
			const auto& edge_info = edge_info_[_edge_info_id];
			const auto& from_vertex = base_surface.from_vertex_handle(edge_info.halfedge1_);
			const auto& to_vertex = base_surface.to_vertex_handle(edge_info.halfedge1_);
			return (base_surface.point(from_vertex) - base_surface.point(to_vertex)).length();
		}
		else
		{
			cout << "ERROR: ShellAssembly::GetEdgeLength: edge id out of range!" << endl;
		}
	}
	else
	{
		cout << "ERROR: ShellAssembly::GetEdgeLength: base surface is null!" << endl;
	}
	return -1.0;
}

void ShellAssembly::ComputeEdgeContactInfo(const std::vector<std::vector<int>>& _parts_faces)
{
	const OpenPolyMesh& base_surface = *base_surface_->GetBaseSurface();

	vector<int> faces_parts(base_surface.n_faces(), -1);// which part does the face belong to
	for (int iPart = 0; iPart < _parts_faces.size(); ++iPart)
	{
		for (int iFace = 0; iFace < _parts_faces[iPart].size(); ++iFace)
		{
			assert(faces_parts[_parts_faces[iPart][iFace]] == -1);

			faces_parts[_parts_faces[iPart][iFace]] = iPart;
		}
	}

	edge_info_.clear();
	for (const auto& iEdge : base_surface.edges())
	{
		const auto& face_handle0 = iEdge.h0().face();
		const auto& face_handle1 = iEdge.h1().face();
		EdgeInfo edge_info;

		if (face_handle0.is_valid() && face_handle1.is_valid())
		{
			int part_id0 = faces_parts[face_handle0.idx()];
			int part_id1 = faces_parts[face_handle1.idx()];
			if (part_id0 != part_id1)
			{
				edge_info.state_ = EdgeState::CONTACT_EDGE;
			}
			else
			{
				edge_info.state_ = EdgeState::WITHIN_PART;
			}
			edge_info.part1_id_ = part_id0;
			edge_info.part2_id_ = part_id1;

			edge_info.halfedge1_ = iEdge.h0();
			edge_info.halfedge2_ = iEdge.h1();

		}
		else if (face_handle0.is_valid() && (!face_handle1.is_valid()))
		{
			int part_id0 = faces_parts[face_handle0.idx()];
			assert(part_id0 != -1);

			edge_info.state_ = EdgeState::BASE_BOUNDARY;
			edge_info.part1_id_ = part_id0;
			edge_info.part2_id_ = -1;

			edge_info.halfedge1_ = iEdge.h0();
			edge_info.halfedge2_.invalidate();
		}
		else if (face_handle1.is_valid() && (!face_handle0.is_valid()))
		{
			int part_id0 = faces_parts[face_handle1.idx()];
			assert(part_id0 != -1);
			edge_info.state_ = EdgeState::BASE_BOUNDARY;
			edge_info.part1_id_ = part_id0;
			edge_info.part2_id_ = -1;

			edge_info.halfedge1_ = iEdge.h1();
			edge_info.halfedge2_.invalidate();
		}
		else
		{
			assert(false);// both face handles are invalid
		}

		assert(edge_info_.size() == iEdge.idx());
		edge_info_.push_back(edge_info);
	}

}

bool ShellAssembly::ComputePartGeometry_Intersect(double _offset_distance, bool _crop_collision, RenderElements& _render)
{
	//base_surface_->ComputeShellBlocks(_offset_distance);

// 1. offset vertices
// 2. add top faces, and offset faces
// 3. for each edge, if edge is on boundary, add side faces for the edge

	bool is_part_valid = true;

	const OpenPolyMesh& base_surface = *base_surface_->GetBaseSurface();
	for (int iPart = 0; iPart < part_blocks_.size(); ++iPart)
	{
		const auto& blocks_top = *part_blocks_[iPart].GetBlocksTop();
		const auto& blocks_top_vertices = *part_blocks_[iPart].GetBlocksTopVertex();// the top vertex handle in the base_surface
		const auto& blocks_top_vertices_info = *part_blocks_[iPart].GetBlocksTopVerticesInfo();

		OpenPolyMesh part;// shell
		// ==============================================================================================================
		// 0. add base mesh vertices
		// ==================================================================================================================================
		vector<OpenMesh::VertexHandle> part_top_vertices(blocks_top_vertices.size());// the top vertex handle in the part mesh
		for (int iVertex = 0; iVertex < blocks_top_vertices.size(); ++iVertex)
		{
			part_top_vertices[iVertex] = part.add_vertex(base_surface.point(blocks_top_vertices[iVertex]));
		}

		// ==============================================================================================================
		// 1. find and add offset vertices
		// ==================================================================================================================================
		std::vector<OpenMesh::Vec3f> offset_vertices(blocks_top_vertices.size());
		for (int iVertex = 0; iVertex < blocks_top_vertices.size(); ++iVertex)
		{
			OpenMesh::Vec3d vertex_offset_direction;

			if (blocks_top_vertices_info[iVertex].is_boundary_ == true)
			{
				// offset along the intersection line of the two faces offset from edges

				//const OpenMesh::HalfedgeHandle& halfedge0 = base_surface.halfedge_handle(blocks_top_vertices_info[iVertex].edge0_, 0);
				//const OpenMesh::HalfedgeHandle& hafledge1 = base_surface.halfedge_handle(blocks_top_vertices_info[iVertex].edge1_, 0);
				const OpenMesh::HalfedgeHandle& halfedge0 = blocks_top_vertices_info[iVertex].halfedge0_;
				const OpenMesh::HalfedgeHandle& hafledge1 = blocks_top_vertices_info[iVertex].halfedge1_;
				OpenMesh::Vec3d intersection_line;
				// output intersection_line already normalized
				base_surface_->TwoEdgeOffsetIntersectionLine(intersection_line, halfedge0, hafledge1);

				// the intersection line should be the opposite direction of the normal of the base face
				if (intersection_line.dot(base_surface.normal(base_surface.face_handle(halfedge0))) > 0)
				{
					intersection_line = -intersection_line;
				}
				if (intersection_line.dot(base_surface.normal(base_surface.face_handle(hafledge1))) > 0)
				{
					cout << " !!!!!!!!!!ERROR!!!!!!!!!! ShellAssembly::ComputePartGeometry vertex offset direction opposite to face0 but not opposite to face1 !!!!!!!" << endl;

					is_part_valid = false;

					bool render_debug = false;
					if (render_debug)
					{
						// draw halfedge0 and halfedge1
						// first convert openmesh point to Eigen::Vector3d
						Eigen::Vector3d p0(base_surface.point(base_surface.from_vertex_handle(halfedge0))[0],
							base_surface.point(base_surface.from_vertex_handle(halfedge0))[1],
							base_surface.point(base_surface.from_vertex_handle(halfedge0))[2]);
						Eigen::Vector3d p1(base_surface.point(base_surface.to_vertex_handle(halfedge0))[0],
							base_surface.point(base_surface.to_vertex_handle(halfedge0))[1],
							base_surface.point(base_surface.to_vertex_handle(halfedge0))[2]);
						Eigen::Vector3d p2(base_surface.point(base_surface.from_vertex_handle(hafledge1))[0],
							base_surface.point(base_surface.from_vertex_handle(hafledge1))[1],
							base_surface.point(base_surface.from_vertex_handle(hafledge1))[2]);
						Eigen::Vector3d p3(base_surface.point(base_surface.to_vertex_handle(hafledge1))[0],
							base_surface.point(base_surface.to_vertex_handle(hafledge1))[1],
							base_surface.point(base_surface.to_vertex_handle(hafledge1))[2]);
						// draw the two edges
						_render.AddEdge(p0, p1, Eigen::Vector3d(1, 0, 0));
						_render.AddEdge(p2, p3, Eigen::Vector3d(1, 0, 0));
						// draw the intersection line
						Eigen::Vector3d p4(base_surface.point(blocks_top_vertices[iVertex])[0],
							base_surface.point(blocks_top_vertices[iVertex])[1],
							base_surface.point(blocks_top_vertices[iVertex])[2]);
						Eigen::Vector3d intersection_line_eigen(intersection_line[0], intersection_line[1], intersection_line[2]);
						Eigen::Vector3d p5 = p4 + intersection_line_eigen * 0.1;
						_render.AddEdge(p4, p5, Eigen::Vector3d(0, 1, 1));

						OpenMesh::Vec3d intersection_line_debug;

						base_surface_->TwoEdgeOffsetIntersectionLine(intersection_line_debug, halfedge0, hafledge1, &_render, true);
					}
				}

				vertex_offset_direction = intersection_line;
			}
			else
			{
				// offset along the vertex normal (opposite direction)
				vertex_offset_direction = -base_surface.normal(blocks_top_vertices[iVertex]);

			}


			offset_vertices[iVertex] = base_surface.point(blocks_top_vertices[iVertex])
				+ _offset_distance * vertex_offset_direction;
		}

		vector<OpenMesh::VertexHandle> offset_vertices_handle(offset_vertices.size());// the top vertex handle in the part mesh
		for (int iVertex = 0; iVertex < offset_vertices.size(); ++iVertex)
		{
			offset_vertices_handle[iVertex] = part.add_vertex(offset_vertices[iVertex]);
		}

		// ==============================================================================================================
		// 2. add top faces, and offset faces
		// ==============================================================================================================
		const vector<vector<int>>& faces_local = *part_blocks_[iPart].GetFacesLocalIndex();
		// top faces
		for (int iFace = 0; iFace < faces_local.size(); ++iFace)
		{
			const auto& face = faces_local[iFace];
			vector<OpenMesh::VertexHandle> face_v_handles;
			for (int iVertex = 0; iVertex < face.size(); ++iVertex)
			{
				face_v_handles.push_back(part_top_vertices[face[iVertex]]);
			}
			part.add_face(face_v_handles);
		}
		// for offset faces, the order of vertices should be reversed to faces_local
		for (int iFace = 0; iFace < faces_local.size(); ++iFace)
		{
			const auto& face = faces_local[iFace];
			vector<OpenMesh::VertexHandle> offset_v_handles;
			for (int iVertex = 0; iVertex < face.size(); ++iVertex)
			{
				offset_v_handles.push_back(offset_vertices_handle[face[face.size() - 1 - iVertex]]);
			}
			part.add_face(offset_v_handles);
		}

		// ==============================================================================================================
		// 3. for edge on boundary, add side faces for the edge
		// ==============================================================================================================
		const std::vector<PartBlocks::BoundaryEdge>& boundary_edges = *part_blocks_[iPart].GetBoundaryEdges();
		for (int iBoundaryEdge = 0; iBoundaryEdge < boundary_edges.size(); ++iBoundaryEdge)
		{
			const auto& boundary_edge = boundary_edges[iBoundaryEdge];
			OpenMesh::VertexHandle vertex_from = part_top_vertices[boundary_edge.vertex_local_from_];
			OpenMesh::VertexHandle vertex_to = part_top_vertices[boundary_edge.vertex_local_to_];
			// add side face
			vector<OpenMesh::VertexHandle> side_face_v_handles;
			side_face_v_handles.push_back(vertex_to);
			side_face_v_handles.push_back(vertex_from);
			side_face_v_handles.push_back(offset_vertices_handle[boundary_edge.vertex_local_from_]);
			side_face_v_handles.push_back(offset_vertices_handle[boundary_edge.vertex_local_to_]);
			part.add_face(side_face_v_handles);
		}

		part_blocks_[iPart].SetPartShellMesh(part);
	}

	// =====================================================================================================================
	// resolve possible collision by crop the intersection of two parts
	// =====================================================================================================================

	if (_crop_collision)
	{
		// convert to eigen type
		vector<MatrixXd> parts_vertices(part_blocks_.size());
		vector<MatrixXi> parts_faces(part_blocks_.size());
		for (int iPart = 0; iPart < part_blocks_.size(); ++iPart)
		{
			OpenPolyMesh part = *part_blocks_[iPart].GetPartShellMesh();
			part.triangulate();
			PolyMesh2Matrix(part, parts_vertices[iPart], parts_faces[iPart]);
		}

		for (int iPart = 0; iPart < part_blocks_.size(); ++iPart)
		{
			MatrixXd v_i = parts_vertices[iPart];
			MatrixXi f_i = parts_faces[iPart];
			// crop the intersection of two parts
			for (int jPart = 0; jPart < part_blocks_.size(); ++jPart)
			{
				if (jPart != iPart)
				{
					MatrixXd v_i_croped;
					MatrixXi f_i_croped;
					Eigen::VectorXi J;
					igl::copyleft::cgal::mesh_boolean(v_i, f_i, parts_vertices[jPart], parts_faces[jPart], igl::MESH_BOOLEAN_TYPE_MINUS, v_i_croped, f_i_croped, J);
					// update the part mesh
					v_i = v_i_croped;
					f_i = f_i_croped;
				}
			}
			OpenPolyMesh new_part_i;
			Matrix2PolyMesh(new_part_i, v_i, f_i);

			part_blocks_[iPart].SetPartShellMesh(new_part_i);
		}
	}

	return is_part_valid;
}

bool ShellAssembly::ComputePartGeometry_Cut(double _offset_distance, bool _crop_collision, RenderElements& _render, bool _log_info, int _offset_control,
	Eigen::Vector3d* _offset_boundary_toward)
{
	bool debug_it = 0;
	if (debug_it) key_normals.resize(key_edges.size(), vector<Eigen::Vector3d>(2));

	// mostly the same with ComputePartGeometry_Intersect
	// different section is marked with // DDDDDDDIIIIIIFFFFFFEEEEEERRRRRRREEEEEEENNNNNNTTTTTTT 

	// 1. offset vertices
	// 2. add top faces, and offset faces
	// 3. for each edge, if edge is on boundary, add side faces for the edge

	bool is_part_valid = true;

	const OpenPolyMesh& base_surface = *base_surface_->GetBaseSurface();

	// test using libigl angle weighted normal for offset of inner vertices
	Eigen::MatrixXd base_vertices;
	Eigen::MatrixXi base_faces;
	PolyMesh2Matrix(base_surface, base_vertices, base_faces);
	Eigen::MatrixXd base_normals;
	igl::per_vertex_normals(base_vertices, base_faces, igl::PerVertexNormalsWeightingType::PER_VERTEX_NORMALS_WEIGHTING_TYPE_ANGLE, base_normals);

	// ADD fking intersection test to avoid penetrating over part.!!!!!!!!!!!!!!!!!!!!!!!!
	// TODO input intersector rather than create a new one every time
	igl::embree::EmbreeIntersector intersector;
	Eigen::MatrixXf basemesh_V_float = base_vertices.cast<float>();
	intersector.init(basemesh_V_float, base_faces, true); // true for static geometry

	for (int iPart = 0; iPart < part_blocks_.size(); ++iPart)
	{
		const auto& blocks_top = *part_blocks_[iPart].GetBlocksTop();
		const auto& blocks_top_vertices = *part_blocks_[iPart].GetBlocksTopVertex();// the top vertex handle in the base_surface
		const auto& blocks_top_vertices_info = *part_blocks_[iPart].GetBlocksTopVerticesInfo();

		OpenPolyMesh part;// shell
		// ==============================================================================================================
		// 0. add base mesh vertices
		// ==================================================================================================================================
		vector<OpenMesh::VertexHandle> part_top_vertices(blocks_top_vertices.size());// the top vertex handle in the part mesh
		for (int iVertex = 0; iVertex < blocks_top_vertices.size(); ++iVertex)
		{
			part_top_vertices[iVertex] = part.add_vertex(base_surface.point(blocks_top_vertices[iVertex]));
		}

		// ==============================================================================================================
		// 1. find and add offset vertices
		// ==================================================================================================================================
		std::vector<OpenMesh::Vec3f> offset_vertices(blocks_top_vertices.size());
		std::vector<bool> is_vertex_cannot_offset(blocks_top_vertices.size(), false);
		std::vector<OpenMesh::Vec3d> vertex_offset_directions(blocks_top_vertices.size());
		// compute vertex offset direction
		// find vertex offset direction for each vertex
		//		if the vertex is on the boundary, offset direction is the intersection line of the two faces offset from edges
		//		if the vertex is not on the boundary, offset direction is the opposite direction of the vertex normal
		for (int iVertex = 0; iVertex < blocks_top_vertices.size(); ++iVertex)
		{
			OpenMesh::Vec3d vertex_offset_direction;

			if (blocks_top_vertices_info[iVertex].is_boundary_ == true)
			{
				// offset along the intersection line of the two faces offset from edges

				//const OpenMesh::HalfedgeHandle& halfedge0 = base_surface.halfedge_handle(blocks_top_vertices_info[iVertex].edge0_, 0);
				//const OpenMesh::HalfedgeHandle& hafledge1 = base_surface.halfedge_handle(blocks_top_vertices_info[iVertex].edge1_, 0);
				const OpenMesh::HalfedgeHandle& halfedge0 = blocks_top_vertices_info[iVertex].halfedge0_;
				const OpenMesh::HalfedgeHandle& hafledge1 = blocks_top_vertices_info[iVertex].halfedge1_;

				if (_offset_boundary_toward == nullptr)
				{
					OpenMesh::Vec3d intersection_line;
					// output intersection_line already normalized
					base_surface_->TwoEdgeOffsetIntersectionLine(intersection_line, halfedge0, hafledge1);
					vertex_offset_direction = intersection_line;
				}
				else
				{
					vertex_offset_direction =  OpenMesh::Vec3d((*_offset_boundary_toward)[0], (*_offset_boundary_toward)[1], (*_offset_boundary_toward)[2])
						- base_surface.point(blocks_top_vertices[iVertex]);
					vertex_offset_direction.normalize();
				}


				//for (int iDimension = 0; iDimension < 3; ++iDimension)
				//{
				//	if (std::isnan(vertex_offset_direction[iDimension]) || std::isinf(vertex_offset_direction[iDimension]))
				//	{
				//		cout << "Error: vertex offset direction is NaN or Inf!" << endl;
				//		cout << "vertex_offset_direction: " << vertex_offset_direction << endl;
				//	}
				//	else if (vertex_offset_direction[iDimension] < -1.0 || vertex_offset_direction[iDimension] > 1.0) // too large
				//	{
				//		cout << "Error: vertex offset direction is too large!" << endl;
				//		cout << "vertex_offset_direction: " << vertex_offset_direction << endl;
				//	}
				//}

				// DDDDDDDIIIIIIFFFFFFEEEEEERRRRRRREEEEEEENNNNNNTTTTTTT 
				// offset is valid if vertex is on the same side of the its adjacent faces
				bool is_vertex_on_same_side = true;
				bool side_sign0 = vertex_offset_direction.dot(base_surface.normal(base_surface.face_handle(halfedge0))) > 0;
				for (const auto& iterFace : base_surface.vf_range(blocks_top_vertices[iVertex]))
				{
					if (face2part_map_[iterFace.idx()] == iPart)
					{
						// this adjacent face is in the part
						if (side_sign0 != ((vertex_offset_direction.dot(base_surface.normal(iterFace))) > 0))
						{
							is_vertex_on_same_side = false;
							break;
						}
					}
				}

				if (is_vertex_on_same_side == false)
				{
					// because the intersection line direction cannot be on the same side of the two faces, so the vertex cannot be offset
					is_vertex_cannot_offset[iVertex] = true;
					vertex_offset_direction = OpenMesh::Vec3d(0.0, 0.0, 0.0);

					if (_log_info)
					{
						cout << "find vertex cannot offset" << endl;
						//Eigen::Vector3d p0(base_surface.point(blocks_top_vertices[iVertex])[0],
						//	base_surface.point(blocks_top_vertices[iVertex])[1],
						//	base_surface.point(blocks_top_vertices[iVertex])[2]);
						//Eigen::Vector3d p1 = p0 + Eigen::Vector3d(intersection_line[0], intersection_line[1], intersection_line[2]);
						//_render.AddEdge(p0, p1, Eigen::Vector3d(1, 0, 1));
						//_render.AddPoint(p0, Eigen::Vector3d(1, 0, 1));
						//_render.AddPoint(p1, Eigen::Vector3d(1, 0, 1));
					}
				}
				else
				{
					// all side has same sign
					if (side_sign0 == true)
					{
						// the vertex_offset_direction should be the opposite direction of the normal of the base face
						vertex_offset_direction = -vertex_offset_direction;
					}
				}
			}
			else
			{
				// offset along the vertex normal (opposite direction)
				//vertex_offset_direction = -base_surface.normal(blocks_top_vertices[iVertex]);
				const auto vertex_offset_direction_eigen = -base_normals.row(blocks_top_vertices[iVertex].idx()) / base_normals.row(blocks_top_vertices[iVertex].idx()).norm();
				vertex_offset_direction = OpenMesh::Vec3d(vertex_offset_direction_eigen[0], vertex_offset_direction_eigen[1], vertex_offset_direction_eigen[2]);

				// check if the vertex_offset_direction is nan or too large
				if (std::isnan(vertex_offset_direction[0]) || std::isnan(vertex_offset_direction[1]) || std::isnan(vertex_offset_direction[2]) ||
					std::isinf(vertex_offset_direction[0]) || std::isinf(vertex_offset_direction[1]) || std::isinf(vertex_offset_direction[2]))
				{
					cout << "WARNING: igl normal of vertex is NaN or Inf! use OpenMesh normal instead!" << endl;
					vertex_offset_direction = -base_surface.normal(blocks_top_vertices[iVertex]);
					vertex_offset_direction.normalize();
					if (std::isnan(vertex_offset_direction[0]) || std::isnan(vertex_offset_direction[1]) || std::isnan(vertex_offset_direction[2]) ||
						std::isinf(vertex_offset_direction[0]) || std::isinf(vertex_offset_direction[1]) || std::isinf(vertex_offset_direction[2]))
					{
						cout << "ERROR: OpenMesh normal of vertex is also NaN or Inf! set offset direction to zero!" << endl;
						vertex_offset_direction = OpenMesh::Vec3d(0.0, 0.0, 0.0);
						is_vertex_cannot_offset[iVertex] = true;
					}
				}

			}
			vertex_offset_directions[iVertex] = vertex_offset_direction;
		}


		int offset_method = 1;
		if (offset_method == 1)
		{
			// to avoid local collision, result from the offset
			// 1. for each edge, compute the intersection of the offset line of its two end vertices, we find the local offset max value
			//		if no intersection, then  local offset max value = +infinity
			//		if intersection, then local offset max value = the intersection distance 
			// 2. for each vertex, final offset distance = min{local offset max value of each adjacent edge, input offset distance} 
			// 3. for each vertex, check if the line segment[vertex, offset_vertex] intersect with the base mesh, 
			//		if so, the offset vertex penetrates out the base mesh, then we set the offset vertex to the intersection point(slightly inward)
			
			// 1.
			// when offset_control == 0, use local collision control, when offset_control == 1, no local collision control
			vector<vector<double>> local_offset_max_distance(blocks_top_vertices.size());
			for (int iEdge = 0; iEdge < parts_edges_[iPart].size(); ++iEdge)
			{
				if (_offset_control == 0)
				{
					const int& edge_id = parts_edges_[iPart][iEdge];
					// the two end vertices of the edge
					OpenMesh::VertexHandle vertex1 = base_surface.to_vertex_handle(edge_info_[edge_id].halfedge1_);
					OpenMesh::VertexHandle vertex2 = base_surface.from_vertex_handle(edge_info_[edge_id].halfedge1_);
					//OpenMesh::VertexHandle vertex2 = base_surface.to_vertex_handle(edge_info_[edge_id].halfedge2_);
					int local_vertex1_id = part_blocks_[iPart].GetGlobal2LocalVertexID(vertex1.idx());
					int local_vertex2_id = part_blocks_[iPart].GetGlobal2LocalVertexID(vertex2.idx());

					if (edge_info_[edge_id].state_ != CONTACT_EDGE && edge_info_[edge_id].state_ != BASE_BOUNDARY)
					{
						// no intersection, then local offset max value = +infinity
						local_offset_max_distance[local_vertex1_id].push_back(1000.0);
						local_offset_max_distance[local_vertex2_id].push_back(1000.0);
						continue;
					}

					// ray start point
					const auto& vertex1_pos = base_surface.point(vertex1);
					const auto& vertex2_pos = base_surface.point(vertex2);
					Eigen::Vector3d vertex1_pos_eigen(vertex1_pos[0], vertex1_pos[1], vertex1_pos[2]);
					Eigen::Vector3d vertex2_pos_eigen(vertex2_pos[0], vertex2_pos[1], vertex2_pos[2]);
					// ray direction
					const auto& vertex1_offset_direction = vertex_offset_directions[local_vertex1_id];
					const auto& vertex2_offset_direction = vertex_offset_directions[local_vertex2_id];
					Eigen::Vector3d vertex1_offset_direction_eigen(vertex1_offset_direction[0], vertex1_offset_direction[1], vertex1_offset_direction[2]);
					Eigen::Vector3d vertex2_offset_direction_eigen(vertex2_offset_direction[0], vertex2_offset_direction[1], vertex2_offset_direction[2]);

					// compute the intersection of the two rays
					Eigen::Vector3d intersection_point;
					double intersect_distance1 = 0.0;
					double intersect_distance2 = 0.0;
					bool is_intersect = false;
					double tolerance = 1e-3; // tolerance for intersection, to avoid numerical issues
					if (!vertex1_offset_direction_eigen.isZero(tolerance) && !vertex2_offset_direction_eigen.isZero(tolerance))
					{
						is_intersect = intersectRays(vertex1_pos_eigen, vertex1_offset_direction_eigen,
							vertex2_pos_eigen, vertex2_offset_direction_eigen, intersection_point, intersect_distance1, intersect_distance2);
					}
					if (is_intersect && intersect_distance1 > tolerance && intersect_distance2 > tolerance)
					{
						// update local offset max distance
						local_offset_max_distance[local_vertex1_id].push_back(intersect_distance1);
						local_offset_max_distance[local_vertex2_id].push_back(intersect_distance2);
					}
					else
					{
						// no intersection, then local offset max value = +infinity
						local_offset_max_distance[local_vertex1_id].push_back(1000.0);
						local_offset_max_distance[local_vertex2_id].push_back(1000.0);
					}
				}
				else if (_offset_control == 1) // all set to infinity, no local collision control
				{
					const int& edge_id = parts_edges_[iPart][iEdge];
					// the two end vertices of the edge
					OpenMesh::VertexHandle vertex1 = base_surface.to_vertex_handle(edge_info_[edge_id].halfedge1_);
					OpenMesh::VertexHandle vertex2 = base_surface.from_vertex_handle(edge_info_[edge_id].halfedge1_);
					//OpenMesh::VertexHandle vertex2 = base_surface.to_vertex_handle(edge_info_[edge_id].halfedge2_);
					int local_vertex1_id = part_blocks_[iPart].GetGlobal2LocalVertexID(vertex1.idx());
					int local_vertex2_id = part_blocks_[iPart].GetGlobal2LocalVertexID(vertex2.idx());

					// no intersection, then local offset max value = +infinity
					local_offset_max_distance[local_vertex1_id].push_back(1000.0);
					local_offset_max_distance[local_vertex2_id].push_back(1000.0);
					
				}
				
			}

			// 2.
			//for (int iVertex = 0; iVertex < blocks_top_vertices.size(); ++iVertex)
			//{
			//	offset_vertices[iVertex] = base_surface.point(blocks_top_vertices[iVertex])
			//		+ std::min(_offset_distance, *std::min_element(local_offset_max_distance[iVertex].begin(), local_offset_max_distance[iVertex].end())) 
			//		* vertex_offset_directions[iVertex];
			//}
			vector<double> offset_distance_min(blocks_top_vertices.size());
			for (int iVertex = 0; iVertex < blocks_top_vertices.size(); ++iVertex)
			{
				offset_distance_min[iVertex] = std::min(_offset_distance, *std::min_element(local_offset_max_distance[iVertex].begin(), local_offset_max_distance[iVertex].end()));
			}

			// 3.
			if (1)
			{
				float offset_tolerance = 1e-3;
				for (int iVertex = 0; iVertex < blocks_top_vertices.size(); ++iVertex)
				{
					// ray direction
					const auto& vertex_offset_direction = vertex_offset_directions[iVertex];
					Eigen::Vector3d vertex_offset_direction_eigen(vertex_offset_direction[0], vertex_offset_direction[1], vertex_offset_direction[2]);
					// ray start point
					const auto& vertex_pos = base_surface.point(blocks_top_vertices[iVertex]);
					Eigen::Vector3d vertex_pos_eigen(vertex_pos[0], vertex_pos[1], vertex_pos[2]);
					//Eigen::Vector3d vertex_pos_shifted = vertex_pos_eigen + offset_tolerance * vertex_offset_direction_eigen; // slightly inward to avoid make the ray hit the base mesh at this vertex
					igl::Hit hit;
					bool is_hit = intersector.intersectRay(vertex_pos_eigen.cast<float>(), vertex_offset_direction_eigen.cast<float>(), hit, offset_tolerance, offset_distance_min[iVertex]);

					if (is_hit)
					{
						// intersection found, set the offset vertex to the intersection point(slightly inward)
						//Eigen::Vector3d hit_pos = vertex_pos_eigen + (hit.t - offset_tolerance) * vertex_offset_direction_eigen; // hit position on the line
						// increase the inward distance rather than slightly inward, we set the offset vertex to be 2/3 of the intersection distance
						Eigen::Vector3d hit_pos = vertex_pos_eigen + (0.666 * hit.t) * vertex_offset_direction_eigen; // hit position on the line
						offset_vertices[iVertex] = OpenMesh::Vec3f(hit_pos[0], hit_pos[1], hit_pos[2]);
						if (_log_info)
							cout << "Find vertex offset intersect with base mesh, offset it back to the mesh surface" << endl;

						//_render.AddPoint(hit_pos, Eigen::Vector3d(0, 1, 0));

					}
					else
					{
						// no intersection, set the offset vertex to the offset position
						offset_vertices[iVertex] = vertex_pos + offset_distance_min[iVertex] * vertex_offset_direction;

						// for debug
						if (blocks_top_vertices_info[iVertex].is_boundary_ == false)
						{
							if (offset_distance_min[iVertex] < offset_tolerance)
							{
								// convert offset_vertices[iVertex] to eigen
								Eigen::Vector3d offset_vertex_eigen(offset_vertices[iVertex][0], offset_vertices[iVertex][1], offset_vertices[iVertex][2]);
								_render.AddPoint(offset_vertex_eigen, Eigen::Vector3d(1, 0, 0));
								
								cout << "!!!!!!!ERROR ShellAssembly::ComputePartGeometry_Cut!!!!!!! Non boundary vertex offset distance is too small!!!!!!!!!!!!!" << endl;
							}
						}
					}
				}
			}
		}
		else if (offset_method == 2)
		{
			// naive method
			for (int iVertex = 0; iVertex < blocks_top_vertices.size(); ++iVertex)
			{
				offset_vertices[iVertex] = base_surface.point(blocks_top_vertices[iVertex])
					+ _offset_distance * vertex_offset_directions[iVertex];
			}
		}


		vector<OpenMesh::VertexHandle> offset_vertices_handle(offset_vertices.size());// the top vertex handle in the part mesh
		for (int iVertex = 0; iVertex < offset_vertices.size(); ++iVertex)
		{
			offset_vertices_handle[iVertex] = part.add_vertex(offset_vertices[iVertex]);

			////check nan or inf
			//if (std::isnan(offset_vertices[iVertex][0]) || std::isinf(offset_vertices[iVertex][0]) ||
			//	std::isnan(offset_vertices[iVertex][1]) || std::isinf(offset_vertices[iVertex][1]) ||
			//	std::isnan(offset_vertices[iVertex][2]) || std::isinf(offset_vertices[iVertex][2]))
			//{
			//	cerr << "Error: NaN or Inf detected in offset_vertices[" << iVertex << "]" << endl;
			//	//check vertex_offset_directions
			//	cerr << "vertex_offset_directions: " << vertex_offset_directions[iVertex] << endl;
			//}

			//// visualize all the offset vertices
			//if (iPart == 0)
			//{
			//	Eigen::Vector3d p0(base_surface.point(blocks_top_vertices[iVertex])[0],
			//		base_surface.point(blocks_top_vertices[iVertex])[1],
			//		base_surface.point(blocks_top_vertices[iVertex])[2]);
			//	Eigen::Vector3d p1(offset_vertices[iVertex][0], offset_vertices[iVertex][1], offset_vertices[iVertex][2]);
			//	_render.AddPoint(p1, Eigen::Vector3d(0, 1, 0));
			//	_render.AddEdge(p0, p1, Eigen::Vector3d(0, 1, 0));
			//}
		}

		// ==============================================================================================================
		// 2. add top faces, and offset faces
		// ==============================================================================================================
		const vector<vector<int>>& faces_local = *part_blocks_[iPart].GetFacesLocalIndex();
		// top faces
		for (int iFace = 0; iFace < faces_local.size(); ++iFace)
		{
			const auto& face = faces_local[iFace];
			vector<OpenMesh::VertexHandle> face_v_handles;
			for (int iVertex = 0; iVertex < face.size(); ++iVertex)
			{
				face_v_handles.push_back(part_top_vertices[face[iVertex]]);
			}
			part.add_face(face_v_handles);
		}
		// for offset faces, the order of vertices should be reversed to faces_local
		for (int iFace = 0; iFace < faces_local.size(); ++iFace)
		{
			const auto& face = faces_local[iFace];
			vector<OpenMesh::VertexHandle> offset_v_handles;
			for (int iVertex = 0; iVertex < face.size(); ++iVertex)
			{
				offset_v_handles.push_back(offset_vertices_handle[face[face.size() - 1 - iVertex]]);
			}
			auto face_new_offset = part.add_face(offset_v_handles);

			// visualize edges of the offset face
			if (0)
			{
				for (auto halfedge : part.fh_range(face_new_offset))
				{
					auto from = part.point(part.from_vertex_handle(halfedge));
					auto to = part.point(part.to_vertex_handle(halfedge));
					Eigen::Vector3d p_from(from[0], from[1], from[2]);
					Eigen::Vector3d p_to(to[0], to[1], to[2]);
					_render.AddEdge(p_from, p_to, Eigen::Vector3d(1, 0, 1));
				}
			}
		}

		// ==============================================================================================================
		// 3. for edge on boundary, add side faces for the edge
		// ==============================================================================================================
		const std::vector<PartBlocks::BoundaryEdge>& boundary_edges = *part_blocks_[iPart].GetBoundaryEdges();
		for (int iBoundaryEdge = 0; iBoundaryEdge < boundary_edges.size(); ++iBoundaryEdge)
		{
			const auto& boundary_edge = boundary_edges[iBoundaryEdge];
			OpenMesh::VertexHandle vertex_from = part_top_vertices[boundary_edge.vertex_local_from_];
			OpenMesh::VertexHandle vertex_to = part_top_vertices[boundary_edge.vertex_local_to_];
			// add side face
			vector<OpenMesh::VertexHandle> side_face_v_handles;
			side_face_v_handles.push_back(vertex_to);
			side_face_v_handles.push_back(vertex_from);
			side_face_v_handles.push_back(offset_vertices_handle[boundary_edge.vertex_local_from_]);
			side_face_v_handles.push_back(offset_vertices_handle[boundary_edge.vertex_local_to_]);
			auto face_new = part.add_face(side_face_v_handles);

			//visualize face edges
			if (0)
			{
				for (auto halfedge : part.fh_range(face_new))
				{
					auto from = part.point(part.from_vertex_handle(halfedge));
					auto to = part.point(part.to_vertex_handle(halfedge));
					Eigen::Vector3d p_from(from[0], from[1], from[2]);
					Eigen::Vector3d p_to(to[0], to[1], to[2]);
					_render.AddEdge(p_from, p_to, Eigen::Vector3d(0, 0, 1));
				}
			}

			//// debug
			if (debug_it)
			{
				if (!part.has_face_normals())
				{
					part.request_face_normals();
					//cout << "WARNING BaseSurface::BaseSurface: face normals not given! automatic compute may give opposite direction" << endl;
				}
				part.update_face_normals();
				if (!part.has_vertex_normals())
				{
					part.request_vertex_normals();
				}
				part.update_vertex_normals();
			
			
				for (int iPair = 0; iPair < key_edges.size(); ++iPair)
				{
					for (int iEdge = 0; iEdge < 2; ++iEdge)
					{
						if (key_edges[iPair][iEdge] == base_surface.edge_handle(boundary_edge.halfedge_))
						{
							// notice that one key_edge is shared by 2 parts, we choose the key_contact_pairs[iPair][0] one in the pair
							if (key_contact_pairs[iPair][0] == iPart)
							{								
								auto face_normal = part.normal(face_new);
								key_normals[iPair][iEdge] = Eigen::Vector3d(face_normal[0], face_normal[1], face_normal[2]);
							}
						}
					}
				}
			}
		}



		part_blocks_[iPart].SetPartShellMesh(part);

		// DDDDDDDIIIIIIFFFFFFEEEEEERRRRRRREEEEEEENNNNNNTTTTTTT 
		// 4. test if the part is valid
		// the part should invalid if both vertices of an edge cannot offset
		for (int iBoundaryEdge = 0; iBoundaryEdge < boundary_edges.size(); ++iBoundaryEdge)
		{
			const auto& boundary_edge = boundary_edges[iBoundaryEdge];
			if (is_vertex_cannot_offset[boundary_edge.vertex_local_from_] == true
				&& is_vertex_cannot_offset[boundary_edge.vertex_local_to_] == true)
			{
				is_part_valid = false;
				break;
			}
		}
		// DDDDDDDIIIIIIFFFFFFEEEEEERRRRRRREEEEEEENNNNNNTTTTTTT 

		// visualize the vertices and the offset vertices with same color, and a line between the two
		if (0)
		{
			for (int iVertex = 0; iVertex < blocks_top_vertices.size(); ++iVertex)
			{
				Eigen::Vector3d p0(base_surface.point(blocks_top_vertices[iVertex])[0],
					base_surface.point(blocks_top_vertices[iVertex])[1],
					base_surface.point(blocks_top_vertices[iVertex])[2]);
				Eigen::Vector3d p1(offset_vertices[iVertex][0], offset_vertices[iVertex][1], offset_vertices[iVertex][2]);
				_render.AddEdge(p0, p1, Eigen::Vector3d(0, 1, 0));
				// random color for the vertex each element in (0,1)
				Eigen::Vector3d color(rand() / (double)RAND_MAX, rand() / (double)RAND_MAX, rand() / (double)RAND_MAX);
				_render.AddPoint(p0, color);
				_render.AddPoint(p1, color);
			}
		}

	}

	// =====================================================================================================================
	// resolve possible collision by crop the intersection of two parts
	// =====================================================================================================================

	if (_crop_collision)
	{
		// convert to eigen type
		vector<MatrixXd> parts_vertices(part_blocks_.size());
		vector<MatrixXi> parts_faces(part_blocks_.size());
		for (int iPart = 0; iPart < part_blocks_.size(); ++iPart)
		{
			OpenPolyMesh part = *part_blocks_[iPart].GetPartShellMesh();
			part.triangulate();
			PolyMesh2Matrix(part, parts_vertices[iPart], parts_faces[iPart]);
		}

		for (int iPart = 0; iPart < part_blocks_.size(); ++iPart)
		{
			MatrixXd v_i = parts_vertices[iPart];
			MatrixXi f_i = parts_faces[iPart];
			// crop the intersection of two parts
			for (int jPart = 0; jPart < part_blocks_.size(); ++jPart)
			{
				if (jPart != iPart)
				{
					MatrixXd v_i_croped;
					MatrixXi f_i_croped;
					Eigen::VectorXi J;
					igl::copyleft::cgal::mesh_boolean(v_i, f_i, parts_vertices[jPart], parts_faces[jPart], igl::MESH_BOOLEAN_TYPE_MINUS, v_i_croped, f_i_croped, J);
					// update the part mesh
					v_i = v_i_croped;
					f_i = f_i_croped;
				}
			}
			OpenPolyMesh new_part_i;
			Matrix2PolyMesh(new_part_i, v_i, f_i);

			part_blocks_[iPart].SetPartShellMesh(new_part_i);
		}
	}

	return is_part_valid;

}

bool ShellAssembly::intersectRays(const Eigen::Vector3d& p1, const Eigen::Vector3d& d1, const Eigen::Vector3d& p2, const Eigen::Vector3d& d2, 
	Eigen::Vector3d& intersection, double& _t1, double& _t2) const
{
	// Solve for parameters t1 and t2 in p1 + t1*d1 = p2 + t2*d2
	Eigen::Matrix2d A;
	Eigen::Vector2d b;

	A << d1.x(), -d2.x(),
		d1.y(), -d2.y();

	b << p2.x() - p1.x(),
		p2.y() - p1.y();

	const double eps = 1e-10; // Small tolerance to handle precision issues
	if (std::abs(A.determinant()) < eps) {
		return false; // Matrix is nearly singular, implying parallel or coincident rays
	}


	Eigen::Vector2d t = A.inverse() * b;
	_t1 = t[0];
	_t2 = t[1];

	// Compute intersection point
	intersection = p1 + t[0] * d1;

	// Ensure the intersection is within the positive ray directions
	if (t[0] >= 0 && t[1] >= 0) {
		return true;
	}

	return false;
}
