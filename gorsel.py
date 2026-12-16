"""Grafiklerde Turkce ondalik virgul (eksen sayilari ve metinler)."""
import re
from matplotlib.figure import Figure
from matplotlib.text import Text
from matplotlib.ticker import ScalarFormatter
_virgul = lambda s: re.sub(r"(?<=\d)\.(?=\d)", ",", s)
_bicim, _kaydet = ScalarFormatter.__call__, Figure.savefig
ScalarFormatter.__call__ = lambda self, x, pos=None: _virgul(_bicim(self, x, pos))
def savefig(self, *a, **k):
    for t in self.findobj(Text): t.set_text(_virgul(t.get_text()))
    return _kaydet(self, *a, **k)
Figure.savefig = savefig
