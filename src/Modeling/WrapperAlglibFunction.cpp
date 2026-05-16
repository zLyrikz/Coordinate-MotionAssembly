#include "WrapperAlglibFunction.h"
#include "Design/GeneralKeySearch.h"

// Definition of the static wrapper function
void WrapperAlglibFunction::wrapper_GeneralKeySearchFunction(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr)
{
    // Now we can safely cast the void pointer to a GeneralKeySearch pointer
    GeneralKeySearch* instance = static_cast<GeneralKeySearch*>(_ptr);

    // And call the correct instance's member function
    if (instance) {
        instance->ObjectiveFunction(_x, _f, _ptr);
    }
    else {
        // Handle error case if _ptr is null
        std::cerr << "Error: Null pointer passed to wrapper function!" << std::endl;
    }
}