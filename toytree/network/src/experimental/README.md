# Network object research

The former `network.py` contained an unimplemented `Network` class and
commented copies of older parsers. Those executable stubs and duplicate
implementations have been removed. The supported parser is `parse_network`.

Potential future work includes a directed network object with hybrid-edge
identity, explicit inheritance probabilities, major/minor tree extraction,
network traversal, network serialization, and directed rooting constraints.
It would own add/remove-edge operations rather than inheriting unrestricted
ToyTree mutation. This cleanup does not implement that object.
