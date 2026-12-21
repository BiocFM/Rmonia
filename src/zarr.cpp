#include "zarr.h"
#include <Rcpp.h>

#if defined(__has_include)
#  if __has_include(<Rcppz5/c_api.h>)
#    include <Rcppz5/c_api.h>
#    define RMONIA_RCPPZ5 1
#  endif
#endif

#ifdef RMONIA_RCPPZ5

#include <cstdint>
#include <memory>

cv::Mat readZarrLevel(const std::string& path, const std::vector<std::string>& axes,
                      const std::string& name)
{
    Rcpp::Environment::namespace_env("Rcppz5");
    const Rcppz5_api* api = Rcppz5_load_api();
    if (api == nullptr) {
        Rcpp::stop("The installed Rcppz5 is older than this Rmonia needs. Update "
                   "it, or read ImageArray levels in R with "
                   "options(Rmonia.rcppz5 = FALSE).");
    }

    char err[1024] = "";
    const auto close = [api](Rcppz5_array* a) { api->close(a); };
    const std::unique_ptr<Rcppz5_array, decltype(close)> array(
        api->open(path.c_str(), "", err, sizeof err), close);
    if (!array) {
        Rcpp::stop(name + ": cannot open the zarr array '" + path + "': " + err);
    }
    const size_t nd = api->ndim(array.get());
    if (nd != axes.size()) {
        Rcpp::stop(name + ": the zarr array '" + path + "' does not have the axes of the ImageArray.");
    }
    std::vector<uint64_t> shape(nd);
    api->shape(array.get(), shape.data(), nd);

    // the x, y and channel (c) dimensions, and their steps in the array (C order);
    // any other (z, t) must have a single plane
    int ix = -1, iy = -1, ic = -1;
    std::vector<size_t> steps(nd);
    size_t total = 1;
    for (size_t k = nd; k-- > 0;) {
        steps[k] = total;
        total *= shape[k];
        if (axes[k] == "x") ix = static_cast<int>(k);
        else if (axes[k] == "y") iy = static_cast<int>(k);
        else if (axes[k] == "c") ic = static_cast<int>(k);
        else if (shape[k] != 1) Rcpp::stop(name + " must have a single plane along the " + axes[k] + " axis.");
    }
    if (ix < 0 || iy < 0) Rcpp::stop(name + " has no x or y axis.");
    const int rows = static_cast<int>(shape[iy]), cols = static_cast<int>(shape[ix]);
    const int chans = ic >= 0 ? static_cast<int>(shape[ic]) : 1;
    if (rows < 8 || cols < 8) Rcpp::stop(name + " must be at least 8 x 8 pixels.");
    if (chans < 1 || chans > 4) Rcpp::stop(name + " must have 1 to 4 channels.");

    // the whole level, then into a (rows x cols) cv::Mat with interleaved channels
    std::vector<float> buf(total);
    const std::vector<uint64_t> offset(nd, 0);
    if (api->read(array.get(), offset.data(), shape.data(), RCPPZ5_FLOAT32, buf.data(),
                  err, sizeof err)) {
        Rcpp::stop(name + ": cannot read the zarr array '" + path + "': " + err);
    }
    const size_t sx = steps[ix], sy = steps[iy], sc = ic >= 0 ? steps[ic] : 0;
    cv::Mat img(rows, cols, CV_32FC(chans));
    for (int r = 0; r < rows; ++r) {
        float* out = img.ptr<float>(r);
        for (int q = 0; q < cols; ++q) {
            for (int k = 0; k < chans; ++k) *out++ = buf[r * sy + q * sx + k * sc];
        }
    }
    if (!cv::checkRange(img)) Rcpp::stop(name + " contains NA, NaN or Inf values.");
    return img;
}

#else  // built without Rcppz5

cv::Mat readZarrLevel(const std::string&, const std::vector<std::string>&,
                      const std::string&)
{
    Rcpp::stop("Rmonia was built without Rcppz5, so it cannot read zarr arrays "
               "in C++. Install Rcppz5, then reinstall Rmonia.");
}

#endif

// [[Rcpp::export]]
bool rcppz5_built_cpp()
{
#ifdef RMONIA_RCPPZ5
    return true;
#else
    return false;
#endif
}
