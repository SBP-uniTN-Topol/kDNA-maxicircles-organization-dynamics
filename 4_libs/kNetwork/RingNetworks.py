from enum import Enum


################################################
#                 Ring Enums                   # 
################################################
class RingType(Enum):
    MINIRING_FLAT = 'F'
    MINIRING_DISTORTED = 'D'    
    MAXIRING = 'M'

class RingLocation(Enum):
    BORDER = 'border'
    BULK = 'bulk'
    FLOATING = 'floating'

################################################
#              UTILITY FUNCTIONS               # 
################################################
def describe(o):
    print("print:\t", o)
    print("repr:\t", repr(o))
    print("display:")
    display(o)

    print("GRAPH CONTENT:")
    print("node\t|\tproperty")
    for k,v in o.nodes(data=True):
        print(f"{k}\t| {v}")
