#pragma once
#include <vector>
using std::vector;
class Sampling
{
public:
	// uniformly sample parameters in [0,parameter_sample_num-1]^parameter_num
	// we represent the parameter as (para_1,...,para_n), para_i in [0,parameter_sample_num-1]; (n = parameter_num)
	// the total number of samples is parameter_sample_num^n
	// sample_id = para_1 + para_2*parameter_sample_num + ... + para_n*parameter_sample_num^(n-1)
	Sampling(int _parameter_num, int _parameter_sample_num);
	~Sampling();

	// each element is >= than the corresponding element in _sample_id->(para_1,...,para_n)
	// equal elements are NOT allowed
	void ComputeElementwiseLargerSamples(int _sample_id, vector<int>& _larger_samples) const;
	///  <=;  equal elements are NOT allowed
	void ComputeElementwiseSmallerSamples(int _sample_id, vector<int>& _smaller_samples) const;

	const vector<vector<int>>* GetSamples() const { return &samples_; }// size = total_sample_num_ x parameter_num_
	int GetTotalSampleNum() const { return total_sample_num_; }


private:
	int parameter_num_;
	int parameter_sample_num_;
	int total_sample_num_;
	vector<vector<int>> samples_;

};

