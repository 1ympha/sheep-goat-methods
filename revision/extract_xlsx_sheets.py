#!/usr/bin/env python3
"""Extract selected XLSX worksheets to TSV using only Python's standard library."""

import argparse
import csv
import posixpath
import re
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path


MAIN_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL_NS = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"


def column_number(cell_reference):
    letters = re.match(r"[A-Z]+", cell_reference).group(0)
    value = 0
    for letter in letters:
        value = value * 26 + ord(letter) - 64
    return value


def shared_strings(archive):
    strings = []
    with archive.open("xl/sharedStrings.xml") as stream:
        for event, element in ET.iterparse(stream, events=("end",)):
            if element.tag == MAIN_NS + "si":
                strings.append("".join(node.text or "" for node in element.iter(MAIN_NS + "t")))
                element.clear()
    return strings


def sheet_paths(archive):
    workbook = ET.fromstring(archive.read("xl/workbook.xml"))
    relationships = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
    targets = {node.attrib["Id"]: node.attrib["Target"] for node in relationships}
    paths = {}
    for sheet in workbook.find(MAIN_NS + "sheets"):
        target = targets[sheet.attrib[REL_NS + "id"]]
        if target.startswith("/"):
            path = target.lstrip("/")
        else:
            path = posixpath.normpath(posixpath.join("xl", target))
        paths[sheet.attrib["name"]] = path
    return paths


def rows(archive, path, strings):
    with archive.open(path) as stream:
        for event, element in ET.iterparse(stream, events=("end",)):
            if element.tag != MAIN_NS + "row":
                continue
            values = {}
            for cell in element.findall(MAIN_NS + "c"):
                index = column_number(cell.attrib["r"])
                cell_type = cell.attrib.get("t")
                value_node = cell.find(MAIN_NS + "v")
                if cell_type == "inlineStr":
                    value = "".join(node.text or "" for node in cell.iter(MAIN_NS + "t"))
                elif value_node is None:
                    value = ""
                elif cell_type == "s":
                    value = strings[int(value_node.text)]
                else:
                    value = value_node.text or ""
                values[index] = value
            if values:
                yield [values.get(index, "") for index in range(1, max(values) + 1)]
            else:
                yield []
            element.clear()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("workbook", type=Path)
    parser.add_argument("output_directory", type=Path)
    parser.add_argument("sheets", nargs="+")
    args = parser.parse_args()
    args.output_directory.mkdir(parents=True, exist_ok=True)

    with zipfile.ZipFile(args.workbook) as archive:
        strings = shared_strings(archive)
        paths = sheet_paths(archive)
        for requested in args.sheets:
            if requested not in paths:
                raise SystemExit(f"Worksheet not found: {requested}")
            safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", requested)
            output = args.output_directory / f"{safe_name}.tsv"
            with output.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
                writer.writerows(rows(archive, paths[requested], strings))
            print(output)


if __name__ == "__main__":
    main()
