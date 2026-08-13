# Organic Chemistry Structure Drawer

A Python program that parses organic compound names and generates their 2D structures using Turtle graphics.

This project combines organic chemistry and programming by converting chemical nomenclature into visual molecular structures.

---

## Overview

The program takes the name of an organic compound as input and:

1. Parses the compound name.
2. Identifies the parent carbon chain.
3. Determines the locations of functional groups.
4. Identifies double and triple bonds.
5. Identifies substituents and their locants.
6. Generates the corresponding 2D skeletal structure.

For example, entering:

`3-bromo-2,4-dimethylhept-1-en-5-yne`

causes the program to parse the name and draw the corresponding molecular structure.
![Example molecule](images/example.png)

---

## Examples

### Simple Compound

`3-hydroxypentanedial`
<!-- Add your simple molecule screenshot here -->

![Simple molecule](images/simple.png)

---

### Multiple Bonds and Substituents

`4-bromo-3-chloro-2,6-dimethylhepta-1,5-dien-3-yne`
<!-- Add your complex molecule screenshot here -->

![Complex molecule](images/complex.png)

---

### Halogen Substituents

`1,2-dibromo-3,4-dichloro-5-fluoro-6-iodooctane`
<!-- Add your halogen example screenshot here -->

![Halogen example](images/halogens.png)

---

## Features

- Parses organic compound names using Python
- Determines parent carbon chain length
- Identifies alkane, alkene, alkyne, alcohol, aldehyde, and ketone compounds
- Identifies functional group locants
- Supports single, double, and triple bonds
- Supports alkyl substituents up to decyl
- Supports halogen substituents:
  - Fluoro
  - Chloro
  - Bromo
  - Iodo
- Handles multiple substituents at the same carbon
- Generates 2D line structures using Turtle graphics
- Includes some validation for chemical names supported by the parser

---

## How It Works

The project is divided into three main Python files.

### `parser.py`

Responsible for interpreting the chemical name.

It extracts information such as:

- Chemical type
- Parent chain length
- Functional group locations
- Bond locations
- Substituents and their locations

The parsed information is then passed to the other components of the program.

---

### `chemical.py`

Contains the `Chemical` class, which stores the information extracted from the compound name.

A `Chemical` object contains:

- Compound name
- Chemical type
- Parent chain length
- Functional group locations
- Bond locations
- Substituents

---

### `drawer.py`

Uses the information stored in the `Chemical` object to generate the molecular structure using Python Turtle graphics.

Different functions are responsible for drawing:

- Carbon backbones
- Single bonds
- Double bonds
- Triple bonds
- Functional groups
- Alkyl substituents
- Halogens

---

## Example Parsing

For the compound:

`3-bromo-2,4-dimethylhept-1-en-5-yne`

the parser identifies:

- 7-carbon parent chain
- Double bond: carbon 1
- Triple bond: carbon 5
- Methyl groups: carbons 2 and 4
- Bromine: carbon 3

The drawer then uses this information to construct the line structure.

---

## Technologies

- **Python**
- **Turtle Graphics**
- **Object-Oriented Programming**
- **String Parsing**
- **Dictionaries**
- **Lists**
- **Functions**

---

## How to Run

Clone the repository and run `drawer.py`.

```bash
python drawer.py
