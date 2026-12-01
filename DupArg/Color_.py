from math import floor, ceil
import DupArg.Parameters_ as Params

TEST = True

class Color:

    # 
    # Constructors
    # 

    def __init__(self, values):
        assert len(values) == Params.NUM_GENES, "Color formal invalid: should have %i values; %i were given" % (Params.NUM_GENES, len(values))
        for val in values:
            assert isinstance(val, bool)
        self.values_ = values
    
    @staticmethod
    def from_bools(*values):
        return Color(values)
    
    @staticmethod
    def monochrome(k: int):
        assert 0 <= k < Params.NUM_GENES, "Index %i out of range for color on %i sites" % (k, Params.NUM_GENES)
        return Color([bool(i == k) for i in range(Params.NUM_GENES)])

    @staticmethod
    def all():
        return Color([True] * Params.NUM_GENES)
    
    @staticmethod
    def none():
        return Color([False] * Params.NUM_GENES)
    
    #
    # Display
    #
    
    def __str__(self):
        return "".join(["1" if val else "0" for val in self.values_])
    
    #
    # Accessors
    #

    def active_index(self) -> int:
        active_vals = list(filter(lambda x: x, self.values_))
        assert len(active_vals) == 1, "active_index called, but color %s has %i active values" % (str(self), len(active_vals))
        for i in range(len(self.values_)):
            if self.values_[i]:
                return i
        assert(False)

    def active_indices(self):
        active_vals = list(filter(lambda x: x, self.values_))
        return len(active_vals)

    def on_at(self, index):
        return self.values_[index]
    
    def is_all(self):
        return all(self.values_)
    
    def is_none(self):
        return not any(self.values_)

    def is_monochrome(self):
        active_vals = list(filter(lambda x: x, self.values_))
        return (len(active_vals) == 1)
    
    def monochrome_components(self):
        for i in range(len(self.values_)):
            if self.values_[i]:
                yield Color.monochrome(i)

    #
    # Arithmetic
    #
    
    def __add__(self, other):
        assert type(other) == Color, "Attempted to add Color %s to non-color value %s" % (str(self), str(other))
        return Color([self.values_[i] or other.values_[i] for i in range(len(self.values_))])
    
    def __xor__(self, other):
        assert type(other) == Color, "Attempted to add Color %s to non-color value %s" % (str(self), str(other))
        return Color([self.values_[i] ^ other.values_[i] for i in range(len(self.values_))])
    
    def __mul__(self, other):
        assert type(other) == Color, "Attempted to add Color %s to non-color value %s" % (str(self), str(other))
        return Color([self.values_[i] and other.values_[i] for i in range(len(self.values_))])

    def __radd__(self, other):
        if other == 0:
            # Necessary as some built-in python functions (primarily "sum") begin total with 0
            return self
        else:
            return self.__add__(other)
    
    def __sub__(self, other):
        assert type(other) == Color, "Attempted to add Color %s to non-color value %s" % (str(self), str(other))
        return Color([self.values_[i] and not other.values_[i] for i in range(len(self.values_))])

    @staticmethod
    def disjoint(colorList) -> bool:
        doubleCounted = []
        for i in range(Params.NUM_GENES):
            doubleCounted.append( sum([color.values_[i] for color in colorList]) > 1 )
        return not any(doubleCounted)

    @staticmethod
    def sum(colorList):
        total = Color.none()
        for color in colorList:
            total = total + color
        return total
    
    def before(self, geneIndex: float, inclusive: bool = False):
        """
        Zeroes out all components of color after specified gene
        """
        if inclusive and geneIndex == floor(geneIndex):
            firstNotIncluded = ceil(geneIndex) + 1
        else:
            firstNotIncluded = ceil(geneIndex)
        genesRemaining = Params.NUM_GENES - firstNotIncluded
        return Color(self.values_[0:firstNotIncluded] + [False] * genesRemaining)

    def after(self, geneIndex: float, inclusive: bool = False):
        """
        Zeroes out all components of color before specified gene
        """
        if inclusive and geneIndex == int(geneIndex):
            firstNotIncluded = floor(geneIndex) + 1
        else:
            firstNotIncluded = floor(geneIndex)
        firstIncluded = geneIndex + (0 if inclusive else 1)
        return Color([False] * firstIncluded + self.values_[firstIncluded:])
    
    def convert(self, sourceGene: int, destGene: int):
        if self.on_at(destGene):
            vals = self.values_.copy()
            vals[sourceGene] = True
            vals[destGene] = False
            return Color(vals)
        else:
            return self

    def split(self, breakGene: int):
        return self.before(breakGene, inclusive=False), self.after(breakGene, inclusive=True)

    #
    # Comparison
    #

    def __hash__(self):
        return hash(tuple(self.values_))
    
    def __eq__(self, other):
        if other is None or not isinstance(other, Color):
            return False
        # return self.values_ == other.values_
        any_smaller = any([self.values_[i] and not other.values_[i] for i in range(len(self.values_))])
        any_bigger = any([not self.values_[i] and other.values_[i] for i in range(len(self.values_))])
        return (not any_smaller) and (not any_bigger)
    
    def __ne__(self, other):
        if other is None or not isinstance(other, Color):
            return True
        any_smaller = any([self.values_[i] and not other.values_[i] for i in range(len(self.values_))])
        any_bigger = any([not self.values_[i] and other.values_[i] for i in range(len(self.values_))])
        return any_smaller or any_bigger
    
    def __lt__(self, other):
        any_smaller = any([self.values_[i] and not other.values_[i] for i in range(len(self.values_))])
        any_bigger = any([not self.values_[i] and other.values_[i] for i in range(len(self.values_))])
        return (not any_smaller) and any_bigger
    
    def __gt__(self, other):
        any_smaller = any([self.values_[i] and not other.values_[i] for i in range(len(self.values_))])
        any_bigger = any([not self.values_[i] and other.values_[i] for i in range(len(self.values_))])
        return any_smaller and (not any_bigger)
    
    def __ge__(self, other):
        any_bigger = any([not self.values_[i] and other.values_[i] for i in range(len(self.values_))])
        return not any_bigger
    
    def __le__(self, other):
        any_smaller = any([self.values_[i] and not other.values_[i] for i in range(len(self.values_))])
        return not any_smaller
    
    def span(self):
        return sum(self.values_)
    
def test():
    WHITE = Color.none()
    RAINBOW = Color.all()
    PRIMARY = [ Color.monochrome(i) for i in range(Params.NUM_GENES) ]
    assert Color.sum(PRIMARY) == RAINBOW
    assert WHITE == WHITE
    assert RAINBOW == RAINBOW
    assert WHITE != RAINBOW
    assert WHITE < RAINBOW
    assert WHITE <= RAINBOW
    assert RAINBOW > WHITE
    assert RAINBOW >= WHITE
    for i in range(Params.NUM_GENES):
        assert WHITE + PRIMARY[i] == PRIMARY[i]
        assert RAINBOW + PRIMARY[i] == RAINBOW
        assert WHITE < PRIMARY[i] == PRIMARY[i] < RAINBOW
        assert WHITE  <= PRIMARY[i] <= RAINBOW
        assert RAINBOW > PRIMARY[i] > WHITE
        assert RAINBOW >= PRIMARY[i] >= WHITE
        assert WHITE != PRIMARY[i]
        assert RAINBOW != PRIMARY[i]

    if Params.NUM_GENES > 1:
        R = Color.monochrome(0)
        B = Color.monochrome(1)
        W = Color.none()
        P = Color.all()

        assert W.before(0) == W
        assert W.before(1) == W
        assert R.before(0) == W
        assert R.before(1) == R
        assert B.before(0) == W
        assert B.before(1) == W
        assert P.before(0) == W
        assert P.before(1) == R
        assert W.after(0) == W
        assert W.after(1) == W
        assert R.after(0) == W
        assert R.after(1) == W
        assert B.after(0) == B
        assert B.after(1) == W
        assert P.after(0) == B
        assert P.after(1) == W

        assert P.convert(0,1) == R
        assert R.convert(0,1) == R
        assert B.convert(0,1) == R
        assert W.convert(0,1) == W
        assert P.convert(1,0) == B
        assert R.convert(1,0) == B
        assert B.convert(1,0) == B
        assert W.convert(1,0) == W

if __name__ == "__main__":
    if TEST:
        test()
