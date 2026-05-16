#pragma once
#include "AbstractSearchInfo.h"
#include "alglib/src/ap.h"

class AbstractSearch
{
public:
	AbstractSearch(AbstractSearchInfo* _info);
	~AbstractSearch() = default;


	double Optimize();

private:
	void ObjectiveFunction(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr);

private:
	AbstractSearchInfo* info_;

public:
	// for test
	vector<vector<vector<array<ContactSquare, 2>>>> passed_contacts_;
	
};

