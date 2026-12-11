#ifndef ANA_DETECTOR_TYPE_HPP
#define ANA_DETECTOR_TYPE_HPP

namespace ana {

enum class DetectorType : int {
    Unclassified = -1,
    Silicon = 0,
    LaBr = 1,
    BGO = 2,
    ReferenceSignal = 3,
    Current = 4,
    CeBr = 5,
};

}

#endif
