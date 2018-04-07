#include "ResBos/Histogram.hh"

#ifdef YODA

YODAHistogram::YODAHistogram(const size_t& nbins, const double& lower, const double& upper, const std::string& name, const std::string& path) {
    histogram = Histo1D(nbins,lower,upper,path,name);
}

YODAHistogram::YODAHistogram(const std::vector<double>& binedges, const std::string& name, const std::string& path) {
    histogram = Histo1D(binedges,name,path);
}

void YODAHistogram::Fill(const double& x, const double& wgt) {
    histogram.fill(x,wgt);
}

void YODAHistogram::Scale(const double& scale) {
    histogram.scaleW(scale);
}

void YODAHistogram::Normalize(const double& norm) {
    histogram.normalize(norm);
}

double YODAHistogram::Integral() {
    return histogram.integral();
}

double YODAHistogram::Integral(const size_t& low, const size_t& high) const {
    return histogram.integral(low,high);
}

void YODAHistogram::Save() const {

}

#endif

#ifdef ROOT

ROOTHistogram::ROOTHistogram(const size_t& nbins, const double& lower, const double& upper, const std::string& name, const std::string& path) {
    histogram = new TH1D(name,"",nbins,lower,upper);
}

ROOTHistogram::ROOTHistogram(const std::vector<double>& binedges, const std::string& name, const std::string& path) {
    const size_t nbins = binedges.size();
    double bins[nbins];
    for(size_t i = 0; i < nbins; ++i) bins[i] = binedges[i];
    histogram = new TH1D(name,"",nbins,bins);
}

void ROOTHistogram::Fill(const double& x, const double& wgt) {
    histogram -> Fill(x,wgt);
}

void ROOTHistogram::Scale(const double& scale) {
    histogram -> Scale(scale);
}

void ROOTHistogram::Normalize(const double& norm) {
    histogram -> Scale(norm/Integral());
}

double ROOTHistogram::Integral() {
    return histogram -> Integral();
}

double ROOTHistogram::Integral(const size_t& low, const size_t& high) const {
    return histogram -> Integral(low,high);
}

void ROOTHistogram::Save() const {

}

#endif
