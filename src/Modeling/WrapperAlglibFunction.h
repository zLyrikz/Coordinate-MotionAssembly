#pragma once
#include "alglib/src/ap.h"
#include <functional>

// for pass a member function pointer to a normal function pointer 
class GeneralKeySearch;
class WrapperAlglibFunction
{
public:
	// The static wrapper function now accepts a void* pointer directly
	static void wrapper_GeneralKeySearchFunction(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr);

	////for GeneralKeySearch
	//static void wrapper_GeneralKeySearchFunction(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr)
	//{
	//	broker_GeneralKeySearchFunction(_x, _f, _ptr);
	//}
	//// If error from inline, try use C++ 17 standard
	//inline static std::function<
	//	void(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr)>
	//	broker_GeneralKeySearchFunction; //must be inline

	//for KeySearch
	static void wrapper_KeySearchFunction(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr)
	{
		broker_KeySearchFunction(_x, _f, _ptr);
	}
	// If error from inline, try use C++ 17 standard
	inline static std::function<
		void(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr)>
		broker_KeySearchFunction; //must be inline

	//for AbstractSearch
	static void wrapper_AbstractSearchFunction(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr)
	{
		broker_AbstractSearchFunction(_x, _f, _ptr);
	}
	// If error from inline, try use C++ 17 standard
	inline static std::function<
		void(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr)>
		broker_AbstractSearchFunction; //must be inline

	//for RotationSearch
	static void wrapper_RotationSearchFunction(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr)
	{
		broker_RotationSearchFunction(_x, _f, _ptr);
	}
	// If error from inline, try use C++ 17 standard
	inline static std::function<
		void(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr)>
		broker_RotationSearchFunction; //must be inline


	//for CoordinateDeformOptimize
	static void wrapper_CoordinateDeformOptimizeFunction(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, alglib::real_2d_array& _jacobian, void* _ptr)
	{
		broker_CoordinateDeformOptimizeFunction(_x, _f, _jacobian, _ptr);
	}
	// If error from inline, try use C++ 17 standard
	inline static std::function<
		void(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, alglib::real_2d_array& _jacobian, void* _ptr)>
		broker_CoordinateDeformOptimizeFunction; //must be inline

	//for CoordinateDeformOptimize Rotation Search
	static void wrapper_CoordinateDeformOptimizeRotationSearchFunction(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr)
	{
		broker_CoordinateDeformOptimizeRotationSearchFunction(_x, _f, _ptr);
	}
	// If error from inline, try use C++ 17 standard
	inline static std::function<
		void(const alglib::real_1d_array& _x, alglib::real_1d_array& _f, void* _ptr)>
		broker_CoordinateDeformOptimizeRotationSearchFunction; //must be inline

};
