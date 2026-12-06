import pandas as pd
import rainbow as rb
from datetime import datetime as dt
import struct


def agilent_chrom_df(data_directory: str,
                     chromatogram_file: str = "FID1A.ch"):
    """
    Produce a dataframe containing raw chromatographic data from an Agilent GC-FID
    `Filename.D` directory.

    :param data_directory: Path to the relevant `.D` file.
    :return: A Pandas DataFrame with one row per chromatographic timepoint.
    """

    parsed_directory = rb.read(data_directory)
    chromatography_file = parsed_directory.get_file(chromatogram_file)

    file_info = chromatography_file.metadata
    unit = file_info["unit"]

    chrom_df = pd.DataFrame({"retention_time_min": chromatography_file.xlabels,
                             f"response_{unit}": chromatography_file.data[:, 0]})

    chrom_df.loc[:, "sample_id"] = file_info["notebook"]
    chrom_df.loc[:, "sample_starttime"] = dt.strptime(file_info["date"], r"%d-%b-%y, %H:%M:%S")
    chrom_df.loc[:, "sample_method"] = file_info["method"]

    return chrom_df


def thermo_chrom_df(data_file: str,
                    header_length: int = 38,
                    sep: str = "\t",
                    time_col: str = "Time (min)",
                    signal_col: str = "Value (pA)"):
    """
    Produce a dataframe containing raw chromatographic data from a Thermo Scientific
    GC-FID text file. The text file is pretty much ready to go as-is, but this function
    handles the annoying header and formats the output in the same way as
    the equivalent function for Agilent data.

    :param data_file: Path to the relevant text file.
    :param header_length: How many lines of header before the chromatographic data.
    :param sep: The separator in the chromatographic data.
    :param time_col: Column name for retention time in the file.
    :param signal_col: Column name for signal response in the file.
    :return: A Pandas DataFrame with one row per chromatographic timepoint.
    """

    if not any(data_file.endswith(x) for x in (".txt", ".tsv", ".csv")):
        raise TypeError("Input data file must be a valid text format.")

    sections = {}
    with open(data_file, encoding="utf-8-sig") as f:
        section = None
        for line in f:
            line = line.rstrip("\r\n")
            if line == "Chromatogram Data:":
                break
            if not line:
                section = None
            elif "\t" not in line and line.endswith(":"):
                section = sections.setdefault(line[:-1], {})
            elif section is not None:
                k, _, v = line.partition("\t")
                section[k] = v

    inj_info = sections["Injection Information"]
    chrom_info = sections["Chromatogram Data Information"]

    chrom_df = pd.read_csv(data_file,
                           header=header_length,
                           sep=sep,
                           thousands=",")

    chrom_df.rename(columns={
        time_col: "retention_time_min",
        signal_col: f"response_{chrom_info["Signal Unit"]}"
    }, inplace=True)

    chrom_df.loc[:, "sample_id"] = inj_info["Name"]
    chrom_df.loc[:, "sample_starttime"] = dt.strptime(inj_info["Inject Time"],
                                                      r"%d/%m/%Y %H:%M:%S %z")
    chrom_df.loc[:, "sample_method"] = inj_info["Instrument Method"]

    return chrom_df


def HP_chrom_df(data_file: str,
                signal_correction: float = 1.333,
                sample_rate_Hz: float = 5.0):

    header, raw_signal = decode_HP_chemserver(data_file)
    chrom_df = pd.DataFrame(raw_signal, columns=["response_raw"])
    if signal_correction:
        chrom_df["response_pA"] = chrom_df["response_raw"] * signal_correction
    chrom_df["retention_time_min"] = chrom_df.index.values * 1 / (sample_rate_Hz * 60)
    chrom_df.round({"retention_time_min": 3})
    chrom_df["sample_id"] = header["sample_id"]
    chrom_df["sample_starttime"] = dt.strptime(header["inj_time"],
                                               r"%d %b %y  %I:%M %p")
    chrom_df["sample_method"] = header["method"]

    return chrom_df


def decode_HP_chemserver(data_file: str):
    """
    Decode `.d` files produced by HP ChemServer (old HP GC-FIDs).

    .. note::
        N.B. This was made by giving Claude AI some raw .d files and their data as exported from
        the HP software and asking it to work out the decoding. I've (N Hall, 2026-12-04) verified
        that this function works sans errors for >300 files (M Copley's data from Tell Sabi Abyad)
        but it may not in all cases. All comments written and start of while loop rewritten by me
        without AI.

    :param data_file: Path to the relevant `.d` file
    :returns hdr, vals: The header information as a dictionary and the signal data values as a list
    """

    def extr_hdr(d, start):
        # The byte at the start of the header field is the length of the field in characters, n
        # The next n characters decode to the field's value
        n = d[start]
        return d[start+1:start+1+n].decode('latin1')

    d = open(data_file, 'rb').read()  # Open the file as a continuous string of bytes

    # Use the function above to extract file metadata from known points in the header
    hdr = {'title': extr_hdr(d, 0x04), 'sample_id': extr_hdr(d, 0x18),
           'operator': extr_hdr(d, 0x94), 'inj_time': extr_hdr(d, 0xb2),
           'instrument': extr_hdr(d, 0xd0), 'method': extr_hdr(d, 0xe4)}

    # The header seems to contain the max and min signal values during the run.
    # If these match the max and min of the full decoded data we know we have decoded properly.
    hdr['max_in_header'] = struct.unpack('>I', d[0x122:0x126])[0]
    hdr['min_in_header'] = struct.unpack('>I', d[0x12e:0x132])[0]

    # For this explainer, 0x followed by some digits means that those digits are a hexadecimal
    # number. E.g. 0x10 = 16, 0xfab = 4011.
    # The data are stored in groups of N samples, starting at byte 0x400. The first two bytes in a
    # group seem to be a "header". The first of these two bytes appears always to have value 0x10,
    # while the second is the value of N.

    # Most samples are one word (two bytes) long, a 16-bit signed integer (-32,768 to +32,767)
    # representing the delta in signal value from the last sample.
    # For signal jumps too big to be stored as deltas (e.g. solvent peak) the file flags that
    # the following 4 bytes are a 32-bit signed integer, representing the absolute signal value
    # for that sample.

    # Data start byte, current signal value, list of signal values
    pos, cur, vals = 0x400, 0, []

    while pos + 2 <= len(d):
        gh = d[pos:pos+2]  # Read the sample group header
        # Check that first header byte is 0x10 and that there are more than 0 samples in the group
        if gh[0] != 0x10 or gh[1] == 0:
            break
        pos += 2  # Move past the group header to the first sample

        for _ in range(gh[1]):  # Moving through each sample in the group
            # Unpack the first word in the sample
            w = struct.unpack('>H', d[pos:pos+2])[0]

            # 0x8000 is the flag that this sample has an absolute signal value
            if w == 0x8000:
                # The next 4 bytes are the absolute signal value of the sample point
                cur = struct.unpack('>i', d[pos+2:pos+6])[0]
                pos += 6

            else:  # The word is the difference in signal from the previous sample
                cur += w - 65536 if w >= 32768 else w  # Converts unsigned to signed 16-bit integer
                pos += 2
            vals.append(cur)

    # Having stopped, are there any bytes with non-zero values left? If so, we might have stopped
    # decoding early, e.g. there was a group header with first bit != 0x10 halfway through.
    hdr['trailing_nonzero'] = any(d[pos:])

    # What byte did we stop at? If we stopped early it's useful to know this for debugging.
    hdr['stopped_at'] = pos

    return hdr, vals
