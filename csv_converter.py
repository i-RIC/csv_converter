import sys
import os

import iric

import files_util
import csv_util


def main(cgnsName: str):
    fid = iric.cg_iRIC_Open(cgnsName, iric.CG_MODE_MODIFY)
    foldername = iric.cg_iRIC_Read_String(fid, 'foldername')

    filenames = files_util.list_files(foldername)
    for r_id, filename in enumerate(filenames):
        csvData = csv_util.CsvData(os.path.join(foldername, filename))
        if r_id == 0:
            csvData.output_grid(fid)

        iric.cg_iRIC_Write_Sol_Start(fid)

        iric.cg_iRIC_Write_Sol_Time(fid, csvData.time)
        csvData.output_result(fid)

        iric.cg_iRIC_Write_Sol_End(fid)

    iric.cg_iRIC_Close(fid)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Error: CGNS file name not specified.")
        exit()

    cgnsName = sys.argv[1]
    main(cgnsName)
