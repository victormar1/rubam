"""Header text to dictionary and back, for ``AlignmentHeader``."""

import collections
from collections.abc import Mapping, Sequence

# valid types for SAM headers
VALID_HEADER_TYPES = {
    "HD": Mapping,
    "SQ": Sequence,
    "RG": Sequence,
    "PG": Sequence,
    "CO": Sequence,
}

# order of records within SAM headers
VALID_HEADERS = ("HD", "SQ", "RG", "PG", "CO")

# default type conversions within SAM header records
KNOWN_HEADER_FIELDS = {
    "HD": {"VN": str, "SO": str, "GO": str, "SS": str},
    "SQ": {
        "SN": str,
        "LN": int,
        "AS": str,
        "M5": str,
        "SP": str,
        "UR": str,
        "AH": str,
        "TP": str,
        "DS": str,
        "AN": str,
    },
    "RG": {
        "ID": str,
        "CN": str,
        "DS": str,
        "DT": str,
        "FO": str,
        "KS": str,
        "LB": str,
        "PG": str,
        "PI": str,
        "PL": str,
        "PM": str,
        "PU": str,
        "SM": str,
        "BC": str,
    },
    "PG": {"ID": str, "PN": str, "CL": str, "PP": str, "DS": str, "VN": str},
}

# output order of fields within records. Ensure that CL is at
# the end as parsing a CL will ignore any subsequent records.
VALID_HEADER_ORDER = {
    "HD": ("VN", "SO", "SS", "GO"),
    "SQ": ("SN", "LN", "AS", "M5", "UR", "SP", "AH", "TP", "DS", "AN"),
    "RG": ("ID", "CN", "SM", "LB", "PU", "PI", "DT", "DS", "PL", "FO", "KS", "PG", "PM", "BC"),
    "PG": ("PN", "ID", "VN", "PP", "DS", "CL"),
}


def build_header_line(fields, record):
    """build a header line from `fields` dictionary for `record`"""
    line = ["@%s" % record]
    if record == "CO":
        line.append(fields)
    # user tags
    elif record.islower():
        for key in sorted(fields):
            line.append("%s:%s" % (key, str(fields[key])))
    # defined tags
    else:
        # write fields of the specification
        for key in VALID_HEADER_ORDER[record]:
            if key in fields:
                line.append("%s:%s" % (key, str(fields[key])))
        # write user fields
        for key in fields:
            if not key.isupper():
                line.append("%s:%s" % (key, str(fields[key])))
    return "\t".join(line)


def parts_of_text(text):
    """Give the text with the names and lengths of its @SQ lines."""
    names, lengths = [], []
    for line in text.splitlines():
        if line.startswith("@SQ"):
            fields = dict([x.split(":", 1) for x in line.split("\t")[1:]])
            try:
                names.append(fields["SN"])
                lengths.append(int(fields["LN"]))
            except KeyError:
                raise KeyError("incomplete sequence information in '%s'" % str(fields))
            except ValueError:
                raise ValueError("wrong sequence information in '%s'" % str(fields))
    return text, names, lengths


def parts_of_dict(header_dict):
    """Give the text, names and lengths of a two-level dictionary."""
    lines = []
    # first: defined tags
    for record in VALID_HEADERS:
        if record in header_dict:
            data = header_dict[record]
            if not isinstance(data, VALID_HEADER_TYPES[record]):
                raise ValueError(
                    "invalid type for record {}: {}, expected {}".format(
                        record, type(data), VALID_HEADER_TYPES[record]
                    )
                )
            if isinstance(data, Mapping):
                lines.append(build_header_line(data, record))
            else:
                for fields in header_dict[record]:
                    lines.append(build_header_line(fields, record))
    # then: user tags (lower case), sorted alphabetically
    for record, data in sorted(header_dict.items()):
        if record in VALID_HEADERS:
            continue
        if isinstance(data, Mapping):
            lines.append(build_header_line(data, record))
        else:
            for fields in header_dict[record]:
                lines.append(build_header_line(fields, record))
    text = "\n".join(lines) + "\n"

    names, lengths = [], []
    if "SQ" in header_dict:
        for fields in header_dict["SQ"]:
            try:
                names.append(fields["SN"])
                lengths.append(fields["LN"])
            except KeyError:
                raise KeyError("incomplete sequence information in '%s'" % str(fields))
    return text, names, lengths


def parts_of_references(reference_names, reference_lengths, text, add_sq_text):
    if len(reference_names) != len(reference_lengths):
        raise ValueError("number of reference names and lengths do not match")
    if text is None and add_sq_text:
        text = "".join(
            ["@SQ\tSN:{}\tLN:{}\n".format(x, y) for x, y in zip(reference_names, reference_lengths)]
        )
    return text, reference_names, reference_lengths


def to_dict(header):
    result = collections.OrderedDict()
    for line in str(header).split("\n"):
        line = line.strip(" \0")
        if not line:
            continue
        if not line.startswith("@"):
            raise AssertionError("header line without '@': '%s'" % line)
        fields = line[1:].split("\t")
        record = fields[0]
        if record not in VALID_HEADER_TYPES:
            raise AssertionError("header line with invalid type '%s': '%s'" % (record, line))

        # treat comments
        if record == "CO":
            result.setdefault(record, []).append("\t".join(fields[1:]))
            continue

        known = KNOWN_HEADER_FIELDS[record]
        x = {}
        for idx, field in enumerate(fields[1:]):
            if ":" not in field:
                raise ValueError("malformatted header: no ':' in field")
            key, value = field.split(":", 1)
            if key == "CL":
                # A command line may contain tabs: it takes the rest of the line,
                # unlike in the SAM specification.
                key, value = "\t".join(fields[idx + 1 :]).split(":", 1)
                x[key] = known[key](value)
                break
            # interpret type of known header record tags, default to str
            x[key] = known.get(key, str)(value)

        if VALID_HEADER_TYPES[record] is Mapping:
            if record in result:
                raise ValueError("multiple '%s' lines are not permitted" % record)
            result[record] = x
        else:
            result.setdefault(record, []).append(x)

    # A BAM file may give its references only outside of the text.
    if "SQ" not in result:
        result["SQ"] = [
            {"LN": length, "SN": ref} for ref, length in zip(header.references, header.lengths)
        ]
    return result
