"""
Organic Chemistry Name Parser

Contains functions used to parse organic compound names and extract
information such as chemical type, parent chain length, functional
group locations, substituents, and bond locations.

Author: Graihson Silbiger
"""


from chemical import *


# ============================================================
# Chemical Type
# ============================================================

def chemical_type(name):
    """
    Determines the general chemical type from an organic compound name.

    Parameters:
        name: String containing the chemical compound name.

    Returns:
        A string representing the chemical type.
    """

    if " " not in name:

        if name.endswith('amine'):
            type = 'amine'

        elif name.endswith('amide'):
            type = 'amide'

        elif name.endswith('one'):
            type = 'ketone'

        elif name.endswith('ane'):
            type = 'alkane'

        elif name.endswith('ene'):
            type = 'alkene'

        elif name.endswith('yne'):
            type = 'alkyne'

        elif name.endswith('ol'):
            type = 'alcohol'

        elif name.endswith('al'):
            type = 'aldehyde'

    # Add molecules with spaces later.
    return type


# ============================================================
# Prefix Dictionaries
# ============================================================

# Maps parent-chain prefixes to the number of carbon atoms.
prefixes = {
    'meth': 1,
    'eth': 2,
    'prop': 3,
    'but': 4,
    'pent': 5,
    "hex": 6,
    "hept": 7,
    "oct": 8,
    "non": 9,
    "dec": 10
}

# Reverse mapping from carbon count to parent-chain prefix.
prefixes2 = {
    1: 'meth',
    2: 'eth',
    3: 'prop',
    4: 'but',
    5: 'pent',
    6: 'hex',
    7: 'hept',
    8: 'oct',
    9: 'non',
    10: 'dec'
}

# Maps functional-group prefixes to the number of groups represented.
functional_prefixes = {
    'di': 2,
    'tri': 3,
    'tetr': 4,
    'pent': 5,
    'hex': 6,
    'hept': 7,
    'oct': 8,
    'non': 9,
    'dec': 10
}


# ============================================================
# Functional Group Parsing
# ============================================================

def num_functional_groups(name):
    """
    Determines the number of functional groups represented
    in the chemical name.

    Parameters:
        name: String containing the chemical compound name.

    Returns:
        The number of functional groups.
    """

    number = 1
    chemical_t = chemical_type(name)

    # Alkene, alkyne, and ketone endings contain three
    # characters that need to be removed before checking
    # for multiplicative prefixes.
    if (
        chemical_t == 'alkene'
        or chemical_t == 'alkyne'
        or chemical_t == 'ketone'
    ):

        name = name[: -3]

        for prefix, num in functional_prefixes.items():

            if name.endswith(prefix):
                number = num

    # Alcohol and aldehyde endings contain two characters.
    elif chemical_t == 'alcohol' or chemical_t == 'aldehyde':

        name = name[: -2]

        for prefix, num in functional_prefixes.items():

            if name.endswith(prefix):
                number = num

    return number


def location_of_functional_groups(name):
    """
    Determines the locants of functional groups in a chemical name.

    Parameters:
        name: String containing the chemical compound name.

    Returns:
        A list containing the locations of the functional groups,
        or None if no functional groups are present.
    """

    chemical_t = chemical_type(name)
    number = num_functional_groups(name)
    split_name = name.split('-')
    location = ""

    # Aldehydes are attached to carbon 1 by default.
    if chemical_t == 'aldehyde':

        if name.endswith('dial'):
            return [1, parent_length(name)]

        else:
            return [1]

    elif number > 1:

        # Find the locants associated with multiple functional groups.
        while location == "":

            chunk = split_name.pop()

            if ',' in chunk or chunk.isdigit():

                location = chunk

                if ',' in chunk:
                    location = chunk.split(',')

                else:
                    location = list(chunk)

        # Convert the locants from strings to integers.
        for i in range(len(location)):
            location[i] = int(location[i])

    else:

        # Alkenes and alkynes have special handling for
        # their bond locations.
        if chemical_t == 'alkene' or chemical_t == 'alkyne':

            if parent_length(name) <= 3:
                location = [1]

            else:
                split_name = name.split('-')
                location = split_name[-2]
                location = list(location)

        elif chemical_t == 'alcohol':

            # Alcohols without a locant are assumed to have
            # the functional group at carbon 1.
            split_name = name.split('-')

            if split_name[-1] != 'ol':
                location = [1]

            else:
                location = split_name[-2]
                location = list(location)

        elif chemical_t == 'ketone':

            # Handles the special case of propanone.
            if parent_length(name) == 3:
                location = [2]

            else:
                split_name = name.split('-')
                location = split_name[-2]
                location = list(location)

    if len(location) == 0:
        return None

    for item in location:
        new_location = []
        new_location.append(int(item))

    return new_location


# ============================================================
# Parent Chain Length
# ============================================================

def parent_length(name):
    """
    Determines the number of carbon atoms in the parent chain.

    Parameters:
        name: String containing the chemical compound name.

    Returns:
        The number of carbon atoms in the parent chain.
    """

    chemical_t = chemical_type(name)
    functional_prefix_num = num_functional_groups(name)

    if chemical_t == 'alkane':

        name = name[: -3]

        for prefix, num in prefixes.items():

            if name.endswith(prefix):
                return num

    elif chemical_t == 'alkene':

        for prefix, num in prefixes.items():

            if name[: -3].endswith(prefix):
                return num

        split_name = name.split('-')
        chunk = split_name[-3]

        for prefix, num in prefixes.items():

            if (
                chunk.endswith(prefix)
                or chunk.endswith(prefix + 'a')
            ):
                return num

    elif chemical_t == 'alkyne':

        for prefix, num in prefixes.items():

            if name[: -3].endswith(prefix):
                return num

        split_name = name.split('-')
        chunk = split_name[-3]

        if chunk.endswith('en') or chunk.endswith('ene'):
            chunk = split_name[-5]

        for prefix, num in prefixes.items():

            if (
                chunk.endswith(prefix)
                or chunk.endswith(prefix + 'a')
            ):
                return num

    elif chemical_t == 'alcohol':

        # Super edge case.
        for prefix, num in prefixes.items():

            if (
                name[: -2].endswith(prefix + 'an')
                or name[: -2].endswith(prefix + 'en')
                or name[: -2].endswith(prefix + 'yn')
            ):
                return num

        split_name = name.split('-')

        for chunk in reversed(split_name):

            for prefix, num in prefixes.items():

                if (
                    chunk.endswith(prefix)
                    or chunk.endswith(prefix + 'an')
                    or chunk.endswith(prefix + 'a')
                    or chunk.endswith(prefix + 'ane')
                ):
                    return num

    elif chemical_t == 'aldehyde':

        # Super edge case.
        for prefix, num in prefixes.items():

            if name.endswith('dial'):

                if (
                    name[: -4].endswith(prefix + 'ane')
                    or name[: -4].endswith(prefix + 'ene')
                    or name[: -4].endswith(prefix + 'yne')
                ):
                    return num

            elif (
                name[: -2].endswith(prefix + 'an')
                or name[: -2].endswith(prefix + 'en')
                or name[: -2].endswith(prefix + 'yn')
            ):
                return num

        split_name = name.split('-')

        for chunk in reversed(split_name):

            for prefix, num in prefixes.items():

                if (
                    chunk.endswith(prefix)
                    or chunk.endswith(prefix + 'a')
                ):
                    return num

    elif chemical_t == 'ketone':

        # Edge case for propanone.
        if name.endswith('propanone'):
            return 3

        split_name = name.split('-')

        for chunk in reversed(split_name):

            for prefix, num in prefixes.items():

                if (
                    chunk.endswith(prefix)
                    or chunk.endswith(prefix + 'a')
                    or chunk.endswith(prefix + 'an')
                ):
                    return num


# ============================================================
# Substituent Parsing
# ============================================================

def find_substituents(name):
    """
    Finds the substituents and their locants in a chemical name.

    Parameters:
        name: String containing the chemical compound name.

    Returns:
        A dictionary containing substituent names as keys
        and their locants as values.

    Example:
        3-bromo-5-ethyl-2,4-dimethyldeca-3-en-6-yn-8,9-dione

        -> {
            'bromo': [3],
            'ethyl': [5],
            'methyl': [2, 4]
        }
    """

    result = {}
    substituent_list = []

    # Edge case for short parent chains such as ethene and ethanol,
    # which do not always end with a complete parent-chain prefix.
    if parent_length(name) <= 3:

        if (
            chemical_type(name) == 'alkene'
            or chemical_type(name) == 'alkyne'
        ):

            name = name[: -3]

            if '-' in name:

                split_name = name.split('-')

                for i in range(len(split_name)):

                    chunk = split_name[i]

                    for prefix in prefixes.keys():

                        if chunk.endswith(prefix) and i > 0:

                            chunk = chunk[: -1 * len(prefix)]
                            substituent_list = split_name[: i]
                            substituent_list.append(chunk)

    # If there are no hyphens, there are no parsed substituents.
    if '-' not in name:
        return None

    else:

        split_name = name.split('-')

        for i in range(len(split_name)):

            chunk = split_name[i]

            for prefix in prefixes.keys():

                if chunk.endswith(prefix) and i > 0:

                    chunk = chunk[: -1 * len(prefix)]
                    substituent_list = split_name[: i]
                    substituent_list.append(chunk)

                elif chunk.endswith(prefix + 'a') and i > 0:

                    chunk = chunk[: -1 * (len(prefix) + 1)]
                    substituent_list = split_name[: i]
                    substituent_list.append(chunk)

                elif chunk.endswith(prefix + 'an') and i > 0:

                    chunk = chunk[: -1 * (len(prefix) + 2)]
                    substituent_list = split_name[: i]
                    substituent_list.append(chunk)

                elif chunk.endswith(prefix + 'ane') and i > 0:

                    chunk = chunk[: -1 * (len(prefix) + 3)]
                    substituent_list = split_name[: i]
                    substituent_list.append(chunk)

                elif chunk.endswith(prefix + 'anal') and i > 0:

                    chunk = chunk[: -1 * (len(prefix) + 4)]
                    substituent_list = split_name[: i]
                    substituent_list.append(chunk)

                elif chunk.endswith('anedial') and i > 0:

                    chunk = chunk[: -1 * (len(prefix) + 7)]
                    substituent_list = split_name[: i]
                    substituent_list.append(chunk)

    if len(substituent_list) == 0:
        return None

    # Remove multiplicative prefixes such as di-, tri-, and tetra-
    # from the beginning of substituent names.
    for i in range(len(substituent_list)):

        for functional_prefix in functional_prefixes.keys():

            if substituent_list[i].startswith(functional_prefix):

                substituent_list[i] = (
                    substituent_list[i][len(functional_prefix):]
                )

                break

    # Identify the locants and associate them with the following
    # substituent name.
    for i in range(len(substituent_list)):

        entry = substituent_list[i]

        if entry.isdigit() or ',' in entry:
            result[substituent_list[i + 1]] = entry

    # Convert locants from strings into lists of integers.
    for result_key, result_locant in result.items():

        if result_locant.isdigit():

            result[result_key] = [int(result_locant)]

        else:

            updated_locant = result_locant.split(',')

            for i in range(len(updated_locant)):
                updated_locant[i] = int(updated_locant[i])

            result[result_key] = updated_locant

    return result


# ============================================================
# Bond Parsing
# ============================================================

def find_bonds(name):
    """
    Finds the locations and types of multiple bonds in a chemical name.

    Parameters:
        name: String containing the chemical compound name.

    Returns:
        A dictionary containing bond types and their locants.
    """

    split_name = name.split('-')
    subs = find_substituents(name)
    count = 0

    new_split_name = []

    # Remove substituents from the name so that the remaining
    # components can be examined for multiple bonds.
    if subs != None:

        for substituent, locants in subs.items():

            locants = [str(x) for x in locants]
            count = 0

            for chunk in split_name:

                if not chunk.startswith(substituent):
                    new_split_name.append(chunk)

                if not (chunk == locants and count <= 2 * len(subs)):
                    new_split_name.append(chunk)

                count += 1

    else:
        new_split_name = split_name[:]

    # Extract bond types and their corresponding locants.
    result = {}

    if chemical_type(name) != 'alkane':

        # Handles simple compounds such as propene and propyne.
        if len(new_split_name) == 1:

            # Eliminates ethanol, propanone, etc.
            if not (
                name.endswith('ol')
                or name.endswith('one')
                or name.endswith('al')
            ):

                return {
                    name[-3:]: [1]
                }

    for i, item in enumerate(new_split_name):

        if ',' in item or item.isdigit():

            if (
                'en' in new_split_name[i + 1]
                or 'yn' in new_split_name[i + 1]
            ):

                bond = new_split_name[i + 1]

                result[bond] = new_split_name[i]

    # Convert the extracted bond information into the format
    # used by the drawing functions.
    formatted_result = {}

    for key, value in result.items():

        new_value = []

        for entry in value:

            if entry.isdigit():

                # Formatting breaks down if locant is double digit.
                # Fix later.
                new_value.append(int(entry))

        if (
            key.startswith('en')
            or key.endswith('en')
            or key.endswith('ene')
        ):

            formatted_result['ene'] = new_value

        elif (
            key.startswith('yn')
            or key.endswith('yn')
            or key.endswith('yne')
        ):

            formatted_result['yne'] = new_value

    return formatted_result

# ============================================================
# Checks if the user enters a valid IUPAC name
# ============================================================

def valid_name(name):
    """
    Checks whether a chemical name can be parsed by the program.

    Parameters:
        name: String containing the chemical compound name.

    Returns:
        True if the name can be parsed, otherwise False.
    """

    try:
        chemical_t = chemical_type(name)
        length = parent_length(name)
        functional_locations = location_of_functional_groups(name)
        substituents = find_substituents(name)
        bonds = find_bonds(name)

        if chemical_t is None:
            return False

        if length is None:
            return False

        return True

    except (ValueError, IndexError, KeyError, UnboundLocalError):
        return False

# ============================================================
# Test Cases
# ============================================================

# Test names used during development.
name6 = 'pent-1-yne'
name4 = '3-ethyl-2,4-dimethylocta-1-en-6-yne'
name = 'pentan-3-one'
name3 = 'hexane'
name4 = '1-methylhepta-5-yne-1,3-diol'
name8 = '1,2-dimethylpentane'
name7 = '3-bromo-3,4,6-triethyldeca-2,7-diene'


# ============================================================
# Program Execution / Test
# ============================================================

# Select the compound to parse.
chemical_t = chemical_type(name)

# Determine the length of the parent carbon chain.
length_t = parent_length(name)

# Determine the locations of functional groups.
functional_locations = location_of_functional_groups(name)

# Find all substituents and their locants.
subs = find_substituents(name)

# Find all multiple bonds and their locants.
bonds = find_bonds(name)

# Create a Chemical object containing all parsed information.
chemical = Chemical(
    name,
    chemical_t,
    length_t,
    functional_locations,
    bonds,
    subs
)

print(chemical)