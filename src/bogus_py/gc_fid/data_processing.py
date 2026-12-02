import pandas as pd
import rainbow as rb
from datetime import datetime as dt

def agilent_chrom_df(data_directory: str):
    """
    Produce a dataframe containing raw chromatographic data from an Agilent GC-FID
    `Filename.D` directory.
    
    :param data_directory: Path to the relevant `.D` file.
    :return: A Pandas DataFrame with one row per chromatographic timepoint.
    """

    parsed_directory = rb.read(data_directory)
    chromatography_file = parsed_directory.get_file("FID1A.ch")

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

    print(inj_info)

    def rm_ths_sep(col):
        if type(col) != str:
            return col
        col1 = float(col.replace(",", ""))
        return col1

    chrom_df = pd.read_csv(data_file,
                           header=header_length,
                           sep=sep,
                           converters={
                               time_col: rm_ths_sep,
                               signal_col: rm_ths_sep
                           })

    chrom_df.rename(columns={
        time_col: "retention_time_min",
        signal_col: f"response_{chrom_info["Signal Unit"]}"
    }, inplace=True)

    chrom_df.loc[:, "sample_id"] = inj_info["Name"]
    chrom_df.loc[:, "sample_id"] = dt.strptime(inj_info["Inject Time"], r"%d/%m/%Y %H:%M:%S %z")
    chrom_df.loc[:, "sample_method"] = inj_info["Instrument Method"]

    return chrom_df
