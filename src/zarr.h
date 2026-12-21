#pragma once
#include <opencv2/core.hpp>
#include <string>
#include <vector>

// A level of a zarr-backed ImageArray in a local zarr store, read with Rcppz5:
// a CV_32F image with 1 to 4 channels, rows along y and columns along x. 'axes'
// names the dimensions of the stored array (ImageArray::axes()), 'name' is used
// in error messages. An error if Rmonia was built without Rcppz5 (R
// checks rcppz5_built_cpp() first).
cv::Mat readZarrLevel(const std::string& path, const std::vector<std::string>& axes,
                      const std::string& name);
