#pragma once
#include "KeySearchInfo.h"
#include "alglib/src/ap.h"

class KeySearch
{
public:
    KeySearch(KeySearchInfo* _info);
    double Search();

	vector<ContactModel>* GetPassedContacts() { return &passed_contacts_; }

private:
	void ObjectiveFunction(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr);

private:
    KeySearchInfo* info_;
    vector<ContactModel> passed_contacts_;
};

