#include "Sampling.h"

Sampling::Sampling(int _parameter_num, int _parameter_sample_num)
{
	parameter_num_ = _parameter_num;
	parameter_sample_num_ = _parameter_sample_num;

	total_sample_num_ = pow(parameter_sample_num_, parameter_num_);
	samples_.resize(total_sample_num_, vector<int>(parameter_num_));
	for (int iSample = 0; iSample < total_sample_num_; iSample++)
	{
		int num = iSample;
		// regard each parameter is a digit of a number, the digit is in [0,parameter_sample_num-1]
		for (int iDigit = 0; iDigit < parameter_num_; iDigit++)
		{
			int current_digit = num % parameter_sample_num_;
			samples_[iSample][iDigit] = current_digit;
			num /= parameter_sample_num_;// go to the next digit
		}
	}
}

Sampling::~Sampling()
{
}

void Sampling::ComputeElementwiseLargerSamples(int _sample_id, vector<int>& _larger_samples) const
{
	_larger_samples.clear();
	_larger_samples.reserve(int(double(total_sample_num_) / 2.0));
	for (int iSample = 0; iSample < total_sample_num_; iSample++)
	{
		bool is_larger = true;
		bool is_equal = true;
		for (int iDigit = 0; iDigit < parameter_num_; iDigit++)
		{
			if (samples_[iSample][iDigit] < samples_[_sample_id][iDigit])
			{
				is_larger = false;// only >= is allowed
				is_equal = false;
				break;
			}
			else if (samples_[iSample][iDigit] > samples_[_sample_id][iDigit])
			{
				is_equal = false;
			}
		}
		if (is_larger && (!is_equal))
		{
			_larger_samples.push_back(iSample);
		}
	}
}

void Sampling::ComputeElementwiseSmallerSamples(int _sample_id, vector<int>& _smaller_samples) const
{
	_smaller_samples.clear();
	_smaller_samples.reserve(int(double(total_sample_num_) / 2.0));
	for (int iSample = 0; iSample < total_sample_num_; iSample++)
	{
		bool is_smaller = true;
		bool is_equal = true;
		for (int iDigit = 0; iDigit < parameter_num_; iDigit++)
		{
			if (samples_[iSample][iDigit] > samples_[_sample_id][iDigit])
			{
				is_smaller = false;// only <= is allowed
				is_equal = false;
				break;
			}
			else if (samples_[iSample][iDigit] < samples_[_sample_id][iDigit])
			{
				is_equal = false;
			}

		}
		if (is_smaller && (!is_equal))
		{
			_smaller_samples.push_back(iSample);
		}
	}
}
