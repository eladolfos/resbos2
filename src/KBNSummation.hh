#ifndef KBNSummation_HH
#define KBNSummation_HH

// Class to store information needed for KBN Summation to improve summation when using a multithreaded calculation
class KBNSummation{
    public:
        KBNSummation(): sum{0}, correction{0} { };
        inline double GetSum() noexcept {return sum + correction;};
        void AddTerm(double value) noexcept{
            double t = sum + value;
            if(std::abs(sum) >= std::abs(value)){
                correction += ((sum - t) + value);
            } else {
                correction += ((value - t) + sum);
            }
            sum = t;};
        inline void Reset() noexcept {sum = 0; correction = 0;} ;
    private:
        double sum, correction;
};

////Below are functions for preforming the modified Kahan Summation, to ensure that the number of threads does
////not effect the result for a fixed random seed
//void KBNSummation::AddTerm(double value) noexcept { ///Function to add a value to the sum that is being calculated and keep the correction term
//    double t = sum + value;
//    if(std::abs(sum) >= std::abs(value)){
//        correction += ((sum - t) + value);
//    } else {
//        correction += ((value - t) + sum);
//    }
//    sum = t;
//}

#endif
