"""Warnings issued by ASteCA, shown as ``UserWarning: message`` in lines of at most
``WIDTH`` characters (without the path of the file that issued them and its source
line)"""

import textwrap
import warnings
from collections.abc import Sequence

# Maximum length of the lines of a printed warning
WIDTH = 80


class ASteCAWarning(UserWarning):
    """Warning issued by ASteCA (a ``UserWarning``)"""


def warn(message: str, stacklevel: int = 1, lines: Sequence[str] = ()) -> None:
    """Issue an :py:class:`ASteCAWarning`, with the line breaks and repeated spaces of
    ``message`` collapsed into single spaces

    :param message: Warning message
    :type message: str
    :param stacklevel: As in ``warnings.warn``, counted from the caller of this
        function: ``1`` (default) is the line that calls :py:func:`warn`
    :type stacklevel: int
    :param lines: Lines shown after ``message``, each one starting a new line, with
        their spaces kept (e.g.: the rows of a table)
    :type lines: Sequence[str]
    """
    text = "\n".join([" ".join(message.split()), *lines])
    warnings.warn(text, ASteCAWarning, stacklevel=stacklevel + 1)


_formatwarning = warnings.formatwarning


def _format(message, category, filename, lineno, line=None) -> str:
    """Short format for :py:class:`ASteCAWarning`, each of its lines wrapped at
    ``WIDTH`` characters, preceded by an empty line (to separate it from the previous
    output); the original format for any other warning"""
    if issubclass(category, ASteCAWarning):
        text = f"UserWarning: {message}".split("\n")
        return "\n" + "\n".join(textwrap.fill(t, WIDTH) for t in text) + "\n"
    return _formatwarning(message, category, filename, lineno, line)


warnings.formatwarning = _format
