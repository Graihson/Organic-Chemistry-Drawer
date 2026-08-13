class Chemical:
    """
    Stores the chemical information parsed from an organic
    compound name.

    Attributes:
        name: The name of the chemical compound.
        type: The general chemical type of the compound.
        length: The number of carbon atoms in the parent chain.
        functional_locations: Locants of functional groups.
        bonds: Types and locations of multiple bonds.
        substituents: Substituents and their locations.
    """

    def __init__(
        self,
        name,
        type,
        length,
        functional_locations={},
        bonds={},
        substituents={}
    ):
        """
        Initializes a Chemical object.

        Parameters:
            name: Name of the chemical compound.
            type: General chemical type.
            length: Number of carbon atoms in the parent chain.
            functional_locations: Locations of functional groups.
            bonds: Types and locations of multiple bonds.
            substituents: Names and locations of substituents.
        """

        self.name = name
        self.type = type
        self.length = length
        self.functional_locations = functional_locations
        self.bonds = bonds
        self.substituents = substituents

    def __str__(self):
        """
        Returns a readable string representation of the Chemical object.

        Returns:
            A string containing the parsed chemical information.
        """

        return (
            f'name {self.name}, '
            f'type {self.type}, '
            f'length {self.length}, '
            f'functional locants: {self.functional_locations} '
            f'bonds: {self.bonds}, '
            f'substituents: {self.substituents}'
        )