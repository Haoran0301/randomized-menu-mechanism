"""Coarse check by direct integration of revenues of the unshifted reference rows."""
from fractions import Fraction as F
import json
import broad
import integrals as ig
import prices

if __name__ == "__main__":
    broad.check_wing_range()
    width=F(1,100000)
    bounds,count=ig.integrate("reference_row",width,ig.tables(8192))
    result=prices.enclosure_json(*(2*F(z) for z in bounds))
    print(json.dumps(dict(reference_revenue=result,rectangles=count,per_buyer_width=str(width)),indent=2))
