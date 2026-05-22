# A number of custom functions/ classes than are designed to aid with plotting of graphs in Python.
# Good excuse to test out some OOP in python, T. Wilson 01-06-2016

# Custom Plot Colours :: This uses the colours and hex codes given online at;
# http://www.rapidtables.com/web/color/RGB_Color.htm
# to give access to a whole range of different colours.
# Will write as a class for practice.

import os
import re
from cycler import cycler, Cycler
from typing import List, Tuple, Dict, Union

# define the file path to the Colours.csv file, which sits within the Graphing Package
this_dir, this_fname = os.path.split(__file__)
file_path = os.path.join(this_dir, 'Colours.txt')

# Need to read the file in as text, declare
# opens .txt as file object
raw_txt: List[str] = []

with open(file_path) as file:

    raw_txt = file.read().splitlines()


def colours(colour: str, type: str = 'hex') -> Union[str, Tuple[float, ...]]:
    """colours(colour, type) :: Function identifies the name of the colour and returns the correct HEX or RGB key.
        Default return is in HEX.

    :param colour: string variable, name of colour as listed in the table of colours at;
                    http://www.rapidtables.com/web/color/RGB_Color.htm
    :param type: string variable, choices of "hex or "rgb". If colour is not found an error is returned.
    :return: HEX string or RGB tuple
    """
    pass


def colour_cycle(name: str) -> Cycler:
    """colour_cycle(name, type) :: Function returns a cycler instance of a list of colours (in HEX) that can be used
        when plotting multi-plots.

    :param name: string variable matching the list of available colour cycles. Current list includes:
                    'rainbow', 'origin_basic', 'origin_system_colour_list'.
    :return: colour cycle instance
    """
    pass
