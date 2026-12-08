"""Run the tests against src/ when negscope is not installed."""
import os
import sys

SRC = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "src"))
try:
    import negscope  # noqa: F401
except ImportError:
    sys.path.insert(0, SRC)
