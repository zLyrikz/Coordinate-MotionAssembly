#include "PenroseContact.h"
#include <Eigen/Geometry>
#include <unordered_set>
#include <iostream>
#include <numeric>
#include <algorithm> // for std::random_shuffle
using std::count;
using std::cout;
using std::endl;
PenroseContact::PenroseContact(const PartGraph& _part_graph)
{
	part_graph_ = &_part_graph;
	initial_triangle_ = { -1, -1, -1 }; // initialize to invalid triangle

    g_ = std::mt19937(rd_());
}

PenroseContact::~PenroseContact()
{
}

bool PenroseContact::RepeatedRandomSearch()
{
    // try 100 times to find a valid penrose contact
	for (int i = 0; i < 100; i++)
    {
        int success_info = RandomSearch();
        if (success_info == 1)
            return true;
    }
    //cout << "!!!!!!!!!!!!!!!!!!!!Error!!!!!!!!!!!!!!!!!!!!!!!!!! PenroseContact::RepeatedRandomSearch: Cannot find a valid penrose contact after 100 tries." << endl;
	return false;

}

int PenroseContact::RandomSearch()
{
    // 1. find a initial triangle circle in the part graph (randomly)
    // 2. group = initial triangle; gradually add nodes into the group: added nodes should be adjacent to group with at least two edges

    // ---------------------------------------------------------------------------------
    // 1.
    initial_triangle_ = { -1, -1, -1 }; // reset to invalid triangle
    int part_num = part_graph_->GetPartNum();
    const std::vector<Eigen::Vector2i>& all_contact_edges = *part_graph_->GetContactEdgesPointer();
    // the initial triangle includes 3 nodes that are in contact with each other
    // Step 1: Build adjacency list
    std::vector<std::unordered_set<int>> adjacency(part_num);// adjacency[u] contains all vertices that are adjacent to u
    for (const auto& edge : all_contact_edges) {
        int u = edge[0], v = edge[1];
        adjacency[u].insert(v);
        adjacency[v].insert(u);
    }
    // Step 2: Search for triangle using nested loops
    bool triangle_found = false;
    vector<int> nodes(part_num);
	// shuffle nodes to randomize the search
	std::iota(nodes.begin(), nodes.end(), 0);
	std::shuffle(nodes.begin(), nodes.end(), g_);
    for (int u : nodes) {
		if (triangle_found) break;
		//shuffle adjacency[u] to randomize the search
		vector<int> adj_u(adjacency[u].begin(), adjacency[u].end());
		std::shuffle(adj_u.begin(), adj_u.end(), g_);
        for (int v : adj_u) {
            if (v <= u) continue;// skip if v is not greater than u to avoid duplicates
			// shuffle adjacency[v] to randomize the search
			vector<int> adj_v(adjacency[v].begin(), adjacency[v].end());
			std::shuffle(adj_v.begin(), adj_v.end(), g_);
            for (int w : adj_v) {
                if (w <= v || w == u) continue;// skip if w is not greater than v or if w is equal to u to avoid duplicates
                if (adjacency[u].count(w)) {
                    initial_triangle_ = { u, v, w };// u < v < w

                    triangle_found = true;
                    break;
                }
            }
            if (triangle_found) break;
        }
    }


    // ---------------------------------------------------------------------------------
    // 2.
    std::unordered_set<int> group; // current group of nodes
    if (initial_triangle_[0] != -1) {
        group.insert(initial_triangle_[0]);
        group.insert(initial_triangle_[1]);
        group.insert(initial_triangle_[2]);
    }
    else
    {
        //cout << "!!!!!!!!!!!!!!!!!!!!Error!!!!!!!!!!!!!!!!!!!!!!!!!! PenroseContact::RandomSearch: No initial triangle found in the part graph." << endl;
        return -1;
    }
    // Track which nodes have already been added
    std::vector<bool> in_group(part_num, false);
    for (int node : group) in_group[node] = true;

    // Iteratively add nodes to the group
    // A node can be added if it connects to at least two nodes already in the group
    // The process continues until no more nodes can be added
    local_contacts_.clear(); // clear previous local contacts
    const std::vector<Eigen::Vector3d>& part_velocity = *part_graph_->GetPartVelocityPointer();
    bool any_added;
    do {
        any_added = false;

		// randomize the order of candidates to avoid bias
        vector<int> candidates;
        for (int i = 0; i < part_num; ++i) {
            if (!in_group[i]) {
                candidates.push_back(i);
            }
		}

		std::shuffle(candidates.begin(), candidates.end(), g_);

        for (int candidate : candidates) {
            if (in_group[candidate]) continue;

            int connection_count = 0;
            vector<int> connected_nodes; // to store the nodes that connect to the candidate
            for (int neighbor : adjacency[candidate])
            {
                if (group.count(neighbor))
                {
                    ++connection_count;
                    connected_nodes.push_back(neighbor); // store the connected nodes
                    if (connection_count >= 2)
                        break;
                }
            }


            if (connection_count >= 2) {
                group.insert(candidate);
                in_group[candidate] = true;
                any_added = true;

                // Create a local contact for the new part
                LocalPenroseContact new_contact;
                new_contact.part_id_ = candidate;
                new_contact.old_part_id1_ = connected_nodes[0];
                new_contact.old_part_id2_ = connected_nodes[1];
                // Compute the plane normal (cross product of the two edges)
                Eigen::Vector3d edge1 = part_velocity[connected_nodes[0]] - part_velocity[candidate];
                Eigen::Vector3d edge2 = part_velocity[connected_nodes[1]] - part_velocity[candidate];
                new_contact.plane_normal_ = edge1.cross(edge2).normalized(); // ensure the normal is normalized

                local_contacts_.push_back(new_contact);
                //// Debug output
                //std::cout << "Added part " << candidate << " to the group, connected to parts "
                //	<< connected_nodes[0] << " and " << connected_nodes[1]
                //	<< " with plane normal: " << new_contact.plane_normal_.transpose() << "\n";
            }
        }
    } while (any_added);

    // Final validation
    bool all_nodes_included = true;
    for (int i = 0; i < part_num; ++i) {
        if (!in_group[i]) {
            all_nodes_included = false;
            //std::cout << "!!!!!!!!!!!!!!!!!!!!!Error!!!!!!!!!!!!!!!!!!PenroseContact::RandomSearch:: Part " << i << " could not be connected to the group with at least two edges.\n";
            return 0;
        }
    }

    return 1;
}


bool PenroseContact::OldRandomSearch()
{
	// 1. find a initial triangle circle in the part graph (randomly)
	// 2. group = initial triangle; gradually add nodes into the group: added nodes should be adjacent to group with at least two edges

    // ---------------------------------------------------------------------------------
    // 1.
	initial_triangle_ = { -1, -1, -1 }; // reset to invalid triangle
	int part_num = part_graph_->GetPartNum();
	const std::vector<Eigen::Vector2i>& all_contact_edges = *part_graph_->GetContactEdgesPointer();
	// the initial triangle includes 3 nodes that are in contact with each other
    // Step 1: Build adjacency list
	std::vector<std::unordered_set<int>> adjacency(part_num);// adjacency[u] contains all vertices that are adjacent to u
    for (const auto& edge : all_contact_edges) {
        int u = edge[0], v = edge[1];
        adjacency[u].insert(v);
        adjacency[v].insert(u);
    }
    // Step 2: Search for triangle using nested loops
    bool triangle_found = false;
    for (int u = 0; u < part_num && !triangle_found; ++u) {
        for (int v : adjacency[u]) {
			if (v <= u) continue;// skip if v is not greater than u to avoid duplicates
            for (int w : adjacency[v]) {
				if (w <= v || w == u) continue;// skip if w is not greater than v or if w is equal to u to avoid duplicates
                if (adjacency[u].count(w)) {
					initial_triangle_ = { u, v, w };// u < v < w
                    triangle_found = true;
                    break;
                }
            }
            if (triangle_found) break;
        }
    }


    // ---------------------------------------------------------------------------------
    // 2.
    std::unordered_set<int> group; // current group of nodes
    if (initial_triangle_[0] != -1) {
        group.insert(initial_triangle_[0]);
        group.insert(initial_triangle_[1]);
        group.insert(initial_triangle_[2]);
    }
    else
    {
		cout << "!!!!!!!!!!!!!!!!!!!!Error!!!!!!!!!!!!!!!!!!!!!!!!!! PenroseContact::RandomSearch: No initial triangle found in the part graph." << endl;
		return false;
    }
    // Track which nodes have already been added
    std::vector<bool> in_group(part_num, false);
    for (int node : group) in_group[node] = true;

    // Iteratively add nodes to the group
    // A node can be added if it connects to at least two nodes already in the group
    // The process continues until no more nodes can be added
	local_contacts_.clear(); // clear previous local contacts
    const std::vector<Eigen::Vector3d>& part_velocity = *part_graph_->GetPartVelocityPointer();
    bool any_added;
    do {
        any_added = false;
        for (int candidate = 0; candidate < part_num; ++candidate) {
            if (in_group[candidate]) continue;

            int connection_count = 0;
			vector<int> connected_nodes; // to store the nodes that connect to the candidate
            for (int neighbor : adjacency[candidate]) 
            { 
                if (group.count(neighbor)) 
                { 
                    ++connection_count; 
					connected_nodes.push_back(neighbor); // store the connected nodes
                    if (connection_count >= 2) 
                        break; 
                } 
            }


            if (connection_count >= 2) {
                group.insert(candidate);
                in_group[candidate] = true;
                any_added = true;

				// Create a local contact for the new part
				LocalPenroseContact new_contact;
				new_contact.part_id_ = candidate;
				new_contact.old_part_id1_ = connected_nodes[0];
				new_contact.old_part_id2_ = connected_nodes[1];
				// Compute the plane normal (cross product of the two edges)
				Eigen::Vector3d edge1 = part_velocity[connected_nodes[0]] - part_velocity[candidate];
				Eigen::Vector3d edge2 = part_velocity[connected_nodes[1]] - part_velocity[candidate];
				new_contact.plane_normal_ = edge1.cross(edge2).normalized(); // ensure the normal is normalized

				local_contacts_.push_back(new_contact);
				//// Debug output
				//std::cout << "Added part " << candidate << " to the group, connected to parts "
				//	<< connected_nodes[0] << " and " << connected_nodes[1]
				//	<< " with plane normal: " << new_contact.plane_normal_.transpose() << "\n";
            }
        }
    } while (any_added);

    // Final validation
    bool all_nodes_included = true;
    for (int i = 0; i < part_num; ++i) {
        if (!in_group[i]) {
            all_nodes_included = false;
            std::cout << "!!!!!!!!!!!!!!!!!!!!!Error!!!!!!!!!!!!!!!!!!PenroseContact::RandomSearch:: Part " << i << " could not be connected to the group with at least two edges.\n";
			return false;
        }
    }

	return true;
}
