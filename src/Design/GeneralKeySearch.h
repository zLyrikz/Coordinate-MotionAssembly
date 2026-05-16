#pragma once
#include "GeneralKeySearchInfo.h"
#include "Modeling/ContactModel.h"
#include "alglib/src/ap.h"

class GeneralKeySearch
{
public:
    GeneralKeySearch(GeneralKeySearchInfo* _info);
	double Search(int _seed = -1);// set seed negative to use random seed

    vector<ContactModel>* GetPassedContacts() { return &passed_contacts_; }

    void ObjectiveFunction(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr);

private:
    GeneralKeySearchInfo* info_;
    vector<ContactModel> passed_contacts_;
};



