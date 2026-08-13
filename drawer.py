import parser
from chemical import *
import turtle


# ============================================================
# Constants / Setup
# ============================================================

# Number of carbon atoms represented by each alkyl substituent.
prefixes = {
    'methyl': 1,
    'ethyl': 2,
    'propyl': 3,
    'butyl': 4,
    'pentyl': 5,
    "hexyl": 6,
    "heptyl": 7,
    "octyl": 8,
    "nonyl": 9,
    "decyl": 10
}

# ============================================================
# Carbon Backbone Drawing
# ============================================================

def draw_backbone(chemical):
    """
    Draws the carbon backbone of the molecule.

    Takes a Chemical class object and determines the appropriate
    carbon positions and bond types before drawing the backbone.

    Parameters:
        chemical: Chemical object containing the molecular information.

    Returns:
        None
    """

    num_lines = chemical.length - 1
    i = 1
    carbon_positions = [(-150, 150)]
    count = 0

    # Triple bonds require special handling because they affect
    # the geometry of the normal zigzag backbone.
    if 'yne' in chemical.bonds:
        while i < chemical.length:

            # Alternate the direction of the carbon backbone
            # to create the zigzag structure.
            if count % 2 == 0:
                angle = 30
            else:
                angle = -30

            # Check whether the current bond is a triple bond.
            if i in chemical.bonds['yne'] or str(i) in chemical.bonds['yne']:

                new = draw_triple_bond(-angle, carbon_positions[-1])
                carbon_positions.append(new)

                count -= 1

                # Draw the next section of the backbone if this
                # is not the final carbon-carbon bond.
                if not chemical.length - i == 1:
                    newer = draw_zigzag(
                        1,
                        -angle,
                        carbon_positions[-1]
                    )
                    carbon_positions.append(newer[-1])

                i += 1

            else:
                new = draw_zigzag(
                    1,
                    angle,
                    carbon_positions[-1]
                )
                carbon_positions.append(new[-1])

            i += 1
            count += 1

    else:
        # If there are no triple bonds, the entire backbone can
        # be drawn as one continuous zigzag.
        carbon_positions = draw_zigzag(
            num_lines,
            30,
            carbon_positions[0]
        )

    # Add the remaining structural features after the backbone
    # has been positioned.
    draw_double_bonds(chemical, carbon_positions)
    draw_functional_groups(
        chemical.name,
        chemical,
        carbon_positions
    )
    draw_substituents(
        chemical,
        carbon_positions
    )


def draw_triple_bond(angle, start_pos):
    """
    Draws a triple bond starting from a specified carbon position.

    Parameters:
        angle: Direction in which the bond should be drawn.
        start_pos: Starting (x, y) coordinate of the bond.

    Returns:
        The position of the end of the triple bond.
    """

    x, y = start_pos

    # Draw the three parallel lines that represent a triple bond.
    t.up()
    t.setheading(angle)
    t.goto(x, y - 10)
    t.down()
    t.forward(50)

    t.up()
    t.goto(x, y + 10)
    t.down()
    t.forward(50)

    t.up()
    t.goto(x, y)
    t.down()
    t.forward(50)

    return t.position()


def draw_zigzag2(num_lines, start_angle, start_pos):
    """
    Draws a short zigzag chain used for substituents.

    Parameters:
        num_lines: Number of bonds to draw.
        start_angle: Initial direction of the substituent.
        start_pos: Starting coordinate.

    Returns:
        A list containing the carbon positions in the substituent.
    """

    carbon_pos = [start_pos]

    t.up()
    t.goto(start_pos)
    t.down()

    if start_angle == 90:
        for i in range(num_lines):

            if i % 2 == 0:
                t.setheading(90)
                t.forward(50)
            else:
                t.setheading(30)
                t.forward(44)

            carbon_pos.append(t.position())

    if start_angle == 270:
        for i in range(num_lines):

            if i % 2 == 0:
                t.setheading(270)
                t.forward(50)
            else:
                t.setheading(210)
                t.forward(44)

            carbon_pos.append(t.position())

    return carbon_pos


def draw_zigzag(num_lines, start_angle, start_pos):
    """
    Draws the main carbon chain as a zigzag.

    Parameters:
        num_lines: Number of bonds to draw.
        start_angle: Initial direction of the chain.
        start_pos: Starting coordinate.

    Returns:
        A list containing the coordinates of each carbon.
    """

    carbon_pos = [start_pos]

    t.up()
    t.goto(start_pos)
    t.setheading(start_angle)
    t.down()

    for i in range(num_lines):

        # Alternate the direction of each bond to create
        # the characteristic skeletal zigzag structure.
        if i % 2 == 0:
            t.setheading(start_angle)
            t.forward(50)

        else:
            t.setheading(-1 * start_angle)
            t.forward(50)

        carbon_pos.append(t.position())

    return carbon_pos


# ============================================================
# Multiple Bond Drawing
# ============================================================

def draw_double_bonds(chemical, carbon_pos):
    """
    Draws double bonds at the appropriate locants.

    Parameters:
        chemical: Chemical object containing bond information.
        carbon_pos: List of carbon coordinates.

    Returns:
        None
    """

    t.up()
    bonds = chemical.bonds

    for bond_type, locants in bonds.items():

        for locant in locants:

            if bond_type == 'ene':

                x, y = carbon_pos[locant - 1]

                # Offset the second line of the double bond
                # depending on which direction the backbone travels.
                if locant % 2 == 0:
                    angle = -30
                    y -= 10

                else:
                    angle = 30
                    y += 10

                t.goto(x, y)
                t.setheading(angle)
                t.down()
                t.forward(42)
                t.up()


# ============================================================
# Functional Group Drawing
# ============================================================

def draw_functional_groups(name, chemical, carbon_positions):
    """
    Draws functional groups at their specified locants.

    Handles hydroxyl groups and oxo groups while determining
    their orientation based on their position on the backbone.

    Parameters:
        name: Name of the chemical.
        chemical: Chemical object containing functional group data.
        carbon_positions: List of carbon coordinates.

    Returns:
        None
    """

    count = count_locants(chemical)
    j = 0
    k = 0

    # Alkanes have no functional locations, so there is
    # nothing to draw in this case.
    if chemical.functional_locations is not None:

        for locant in set(chemical.functional_locations):

            for i in range(count[locant]):

                start_pos = carbon_positions[locant - 1]
                x1, y1 = start_pos

                # Functional groups attached to the first carbon
                # are drawn using different angles to avoid overlap.
                if locant == 1:
                    angle = 270 - 90 * j
                    j += 1

                # Functional groups attached to the final carbon
                # are handled separately.
                elif locant == chemical.length:
                    angle = 270 + 90 * k
                    k += 1

                else:
                    next_pos = carbon_positions[locant]
                    x2, y2 = next_pos

                    if count[locant] == 1:

                        if y2 < y1:
                            angle = 90

                        elif y2 > y1:
                            angle = 270

                    else:

                        # If multiple functional groups occur at
                        # the same carbon, separate their angles.
                        if y2 < y1:
                            angle = 150 - 120 * i

                        elif y2 > y1:
                            angle = 210 + 120 * i

                # Draw the appropriate functional group.
                if chemical.type == 'alcohol':
                    draw_OH(angle, start_pos)

                elif (
                    chemical.type == 'ketone'
                    or chemical.type == 'aldehyde'
                ):
                    draw_oxo(angle, start_pos)


# ============================================================
# Substituent Drawing
# ============================================================

def draw_substituents(chemical, carbon_positions):
    """
    Draws substituents at their specified locants.

    Handles alkyl groups, hydroxyl groups, oxo groups,
    and halogen substituents.

    Parameters:
        chemical: Chemical object containing substituent data.
        carbon_positions: List of carbon coordinates.

    Returns:
        None
    """

    substituents = chemical.substituents
    functional_count_per_locant = {}

    # Count how many functional groups occur at each locant.
    # This information is used when deciding where to position
    # additional substituents.
    if chemical.functional_locations is not None:

        for locant in chemical.functional_locations:

            if locant in functional_count_per_locant:
                functional_count_per_locant[locant] += 1

            else:
                functional_count_per_locant[locant] = 1

    # Keep track of how many substituents have already been
    # drawn at each locant so that repeated substituents
    # do not overlap.
    drawn_per_locant = {}

    if substituents is not None:

        for substituent, locants in substituents.items():

            # Remove the leading 'a' if it is present in the
            # stored substituent name.
            if substituent.startswith('a'):
                substituent = substituent[1:]

            for locant in locants:

                # Count how many substituents have already
                # been drawn at this locant.
                i = drawn_per_locant.get(locant, 0)
                drawn_per_locant[locant] = i + 1

                start_pos = carbon_positions[locant - 1]

                x1, y1 = start_pos
                next_pos = carbon_positions[locant]
                x2, y2 = next_pos

                t.penup()
                t.goto(start_pos)

                # Determine the direction of the substituent
                # based on the direction of the carbon backbone.
                if y2 < y1:

                    if locant not in functional_count_per_locant:
                        angle = 90 if i % 2 == 0 else 270

                    else:
                        angle = 270 if i % 2 == 0 else 90

                elif y2 > y1:

                    if locant not in functional_count_per_locant:
                        angle = 270 if i % 2 == 0 else 90

                    else:
                        angle = 90 if i % 2 == 0 else 270

                # Draw the appropriate substituent.
                if substituent == 'hydroxy' or substituent == 'hydrox':
                    draw_OH(angle, start_pos)

                elif substituent == 'oxo':
                    draw_oxo(angle, start_pos)

                elif substituent == 'bromo':
                    draw_halogens(
                        'bromine',
                        angle,
                        start_pos
                    )

                elif substituent == 'chloro':
                    draw_halogens(
                        'chlorine',
                        angle,
                        start_pos
                    )

                elif substituent == 'iodo':
                    draw_halogens(
                        'iodine',
                        angle,
                        start_pos
                    )

                elif substituent == 'fluoro':
                    draw_halogens(
                        'fluorine',
                        angle,
                        start_pos
                    )

                else:
                    draw_zigzag2(
                        prefixes[substituent],
                        angle,
                        start_pos
                    )


# ============================================================
# Halogen Drawing
# ============================================================

def draw_halogens(halogen, angle, start_pos):
    """
    Draws a bond to a halogen and labels the endpoint.

    Parameters:
        halogen: Name of the halogen to draw.
        angle: Direction of the bond.
        start_pos: Starting coordinate.

    Returns:
        None
    """

    t.penup()
    t.goto(start_pos)
    t.setheading(angle)
    t.pendown()
    t.forward(50)

    # Get the endpoint of the halogen bond.
    x, y = t.position()

    # Hand-tuned label positions for different bond angles.
    offsets = {
        0: (15, -5),
        30: (12, 0),
        90: (0, 5),
        150: (-12, 0),
        180: (-15, -5),
        210: (-12, -15),
        270: (0, -18),
        330: (12, -15),
        360: (15, -5),
        450: (0, 5)
    }

    dx, dy = offsets[angle]

    # Move to the appropriate position and draw the
    # chemical symbol for the halogen.
    t.penup()
    t.goto(x + dx, y + dy)

    if halogen == 'iodine':
        t.write(
            "I",
            align="center",
            font=("Arial", 12, "normal")
        )

    elif halogen == 'bromine':
        t.write(
            "Br",
            align="center",
            font=("Arial", 12, "normal")
        )

    elif halogen == 'chlorine':
        t.write(
            "Cl",
            align="center",
            font=("Arial", 12, "normal")
        )

    elif halogen == 'fluorine':
        t.write(
            "F",
            align="center",
            font=("Arial", 12, "normal")
        )


# ============================================================
# Hydroxyl Group Drawing
# ============================================================

def draw_OH(angle, start_pos):
    """
    Draws a hydroxyl group (-OH).

    Parameters:
        angle: Direction of the O-H bond.
        start_pos: Starting coordinate.

    Returns:
        None
    """

    # Draw the bond from the carbon to the hydroxyl group.
    t.penup()
    t.goto(start_pos)
    t.setheading(angle)
    t.pendown()
    t.forward(50)

    # Get the endpoint of the bond.
    x, y = t.position()

    # Hand-tuned label positions for different bond angles.
    offsets = {
        0: (15, -5),
        30: (12, 0),
        90: (0, 5),
        150: (-12, 0),
        180: (-15, -5),
        210: (-12, -15),
        270: (0, -18),
        330: (12, -15),
        360: (15, -5),
        450: (0, 5)
    }

    dx, dy = offsets[angle]

    # Position and draw the OH label.
    t.penup()
    t.goto(x + dx, y + dy)

    t.write(
        "OH",
        align="center",
        font=("Arial", 12, "normal")
    )


# ============================================================
# Oxo Group Drawing
# ============================================================

def draw_oxo(angle, start_pos):
    """
    Draws an oxo group using two parallel lines and an oxygen label.

    Parameters:
        angle: Direction of the double bond.
        start_pos: Starting coordinate.

    Returns:
        None
    """

    x, y = start_pos

    # Draw the first line of the C=O double bond.
    t.penup()
    t.goto(x - 2, y)
    t.setheading(angle)
    t.pendown()
    t.forward(50)

    # Draw the second line of the C=O double bond.
    t.penup()
    t.goto(x + 2, y)
    t.setheading(angle)
    t.pendown()
    t.forward(50)

    # Hand-tuned oxygen label positions.
    offsets = {
        90: (0, 55),
        270: (0, -68),
    }

    dx, dy = offsets[angle]

    t.penup()
    t.goto(x + dx + 2, y + dy)

    t.write(
        "O",
        align="center",
        font=("Arial", 12, "normal")
    )


# ============================================================
# Functional Group Locant Counting
# ============================================================

def count_locants(chemical):
    """
    Counts the number of functional groups at each locant.

    Parameters:
        chemical: Chemical object containing functional locations.

    Returns:
        A dictionary mapping each locant to the number of
        functional groups located there.
    """

    count = {}

    # Alkanes have no functional group locations.
    if chemical.functional_locations == None:
        return None

    for locant in chemical.functional_locations:

        if locant in count:
            count[locant] += 1

        else:
            count[locant] = 1

    return count


# ============================================================
# Program Execution
# ============================================================
t = turtle.Turtle()
while True:

    name = turtle.textinput(
        "Organic Chemistry Drawer",
        "Enter a chemical name:"
    )

    # User clicked Cancel
    if name is None:
        break

    # Check if the name is valid
    if parser.valid_name(name):
       

        chemical_t = parser.chemical_type(name)
        length_t = parser.parent_length(name)
        functional_locations = parser.location_of_functional_groups(name)
        subs = parser.find_substituents(name)
        bonds = parser.find_bonds(name)

        chemical = Chemical(
            name,
            chemical_t,
            length_t,
            functional_locations,
            bonds,
            subs
        )

        # Draw the molecule
        draw_backbone(chemical)
        t.penup()
        t.goto((-200, -200))
        # Wait for the user to click before clearing
        turtle.textinput(
            "Continue",
            "Press OK to clear and draw another molecule."
        )

        # Clear the drawing
        t.clear()

    else:
        turtle.textinput(
            "Invalid Name",
            "Invalid or unsupported chemical name."
        )
turtle.bye()