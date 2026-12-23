#include "SegmentComparator.hpp"

bool SegmentComparator::operator()(const Segment& v1, const Segment& v2) const {
  return v1 < v2;
}

