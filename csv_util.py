import csv
import re

import numpy as np

import iric


class CsvData:
    def __init__(self, filename: str):
        self.filename = filename
        self.time = None
        self.dimensions = None
        self.x = []
        self.y = []
        self.z = []
        self.valueNames = []
        self.values = []

        self._load()

    def _load(self):
        """CSVファイルを読み込んでheadersとdataを設定"""
        with open(self.filename, 'r', encoding='utf-8') as f:
            reader = csv.reader(f)
            time_line = next(reader)
            self.time = float(re.search(r'\d+(\.\d+)?', time_line[0]).group())
            dims_line = next(reader)
            self.dimensions = [int(x) for x in dims_line]

            if len(self.dimensions) == 2:
                self._load_structured2d(reader)
            elif len(self.dimensions) == 2:
                self._load_structured3d(reader)

    def _load_structured2d(self, reader):
        self.valueNames = next(reader)[4:]
        self.values = []

        for vname in self.valueNames:
            if is_node_value(vname):
                self.values.append(np.zeros(node_count(self.dimensions), dtype=np.float64))
            elif is_cell_value(vname):
                self.values.append(np.zeros(cell_count(self.dimensions), dtype=np.float64))
            elif is_iedge_value(vname):
                self.values.append(np.zeros(iedge_count(self.dimensions), dtype=np.float64))
            elif is_jedge_value(vname):
                self.values.append(np.zeros(jedge_count(self.dimensions), dtype=np.float64))
            elif is_kedge_value(vname):
                self.values.append(np.zeros(kedge_count(self.dimensions), dtype=np.float64))

        self.x = np.zeros(self.dimensions, dtype=np.float64, order='F')
        self.y = np.zeros(self.dimensions, dtype=np.float64, order='F')

        for j in range(self.dimensions[1]):
            for i in range(self.dimensions[0]):
                line = next(reader)
                self.x[i, j] = float(line[2])
                self.y[i, j] = float(line[3])

                for v_id, value in enumerate(line[4:]):
                    valueName = self.valueNames[v_id]
                    if is_node_value(valueName):
                        self.values[v_id][node_index(i, j, 0, self.dimensions)] = float(value)
                    elif is_cell_value(valueName):
                        if i < self.dimensions[0] - 1 and j < self.dimensions[1] - 1:
                            self.values[v_id][cell_index(i, j, 0, self.dimensions)] = float(value)
                    elif is_iedge_value(valueName):
                        if j < self.dimensions[1] - 1:
                            self.values[v_id][iedge_index(i, j, 0, self.dimensions)] = float(value)
                    elif is_jedge_value(valueName):
                        if i < self.dimensions[0] - 1:
                            self.values[v_id][jedge_index(i, j, 0, self.dimensions)] = float(value)

    def _load_structured3d(self, reader):
        self.valueNames = next(reader)[6:]
        self.values = []

        for vname in self.valueNames:
            if is_node_value(vname):
                self.values.append(np.zeros(node_count(self.dimensions), dtype=np.float64))

            elif is_cell_value(vname):
                self.values.append(np.zeros(cell_count(self.dimensions), dtype=np.float64))

            elif is_iedge_value(vname):
                self.values.append(np.zeros(iedge_count(self.dimensions), dtype=np.float64))

            elif is_jedge_value(vname):
                self.values.append(np.zeros(jedge_count(self.dimensions), dtype=np.float64))

            elif is_kedge_value(vname):
                self.values.append(np.zeros(kedge_count(self.dimensions), dtype=np.float64))

        self.x = np.zeros(self.dimensions, dtype=np.float64, order='F')
        self.y = np.zeros(self.dimensions, dtype=np.float64, order='F')
        self.z = np.zeros(self.dimensions, dtype=np.float64, order='F')

        for k in range(self.dimensions[2]):
            for j in range(self.dimensions[1]):
                for i in range(self.dimensions[0]):
                    line = next(reader)
                    self.x[i, j] = float(line[3])
                    self.y[i, j] = float(line[4])
                    self.z[i, j] = float(line[5])

                    for v_id, value in enumerate(line[6:]):
                        valueName = self.valueNames[v_id]
                        if is_node_value(valueName):
                            self.values[v_id][node_index(i, j, k, self.dimensions)] = float(value)

                        elif is_cell_value(valueName):
                            if i < self.dimensions[0] - 1 and j < self.dimensions[1] - 1 and k < self.dimensions[2] - 1:
                                self.values[v_id][cell_index(i, j, k, self.dimensions)] = float(value)

                        elif is_iedge_value(valueName):
                            if j < self.dimensions[1] - 1 and k < self.dimensions[2] - 1:
                                self.values[v_id][iedge_index(i, j, k, self.dimensions)] = float(value)

                        elif is_jedge_value(valueName):
                            if i < self.dimensions[0] - 1 and k < self.dimensions[2] - 1:
                                self.values[v_id][jedge_index(i, j, k, self.dimensions)] = float(value)

                        elif is_kedge_value(valueName):
                            if i < self.dimensions[0] - 1 and j < self.dimensions[1] - 1:
                                self.values[v_id][kedge_index(i, j, k, self.dimensions)] = float(value)

    def output_grid(self, fid):
        if len(self.dimensions) == 2:
            iric.cg_iRIC_Write_Grid2d_Coords(fid, self.dimensions[0], self.dimensions[1], self.x.flatten(order='F'), self.y.flatten(order='F'))
        elif len(self.dimensions) == 3:
            iric.cg_iRIC_Write_Grid3d_Coords(fid, self.dimensions[0], self.dimensions[1], self.dimensions[2], self.x.flatten(order='F'), self.y.flatten(order='F'), self.z.flatten(order='F'))

    def output_result(self, fid):
        if len(self.dimensions) == 2:
            self._output_result_structured2d(fid)
        elif len(self.dimensions) == 3:
            self._output_result_structured3d(fid)

    def _output_result_structured2d(self, fid):
        for i, name in enumerate(self.valueNames):
            data = self.values[i]
            if is_node_value(name):
                iric.cg_iRIC_Write_Sol_Node_Real(fid, name[2:], data)
            elif is_cell_value(name):
                iric.cg_iRIC_Write_Sol_Cell_Real(fid, name[2:], data)
            elif is_iedge_value(name):
                iric.cg_iRIC_Write_Sol_IFace_Real(fid, name[2:], data)
            elif is_jedge_value(name):
                iric.cg_iRIC_Write_Sol_JFace_Real(fid, name[2:], data)

    def _output_result_structured3d(self, fid):
        for i, name in enumerate(self.valueNames):
            data = self.values[i]
            if is_node_value(name):
                iric.cg_iRIC_Write_Sol_Node_Real(fid, name[2:], data)
            elif is_cell_value(name):
                iric.cg_iRIC_Write_Sol_Cell_Real(fid, name[2:], data)
            elif is_iedge_value(name):
                iric.cg_iRIC_Write_Sol_IFace_Real(fid, name[2:], data)
            elif is_jedge_value(name):
                iric.cg_iRIC_Write_Sol_JFace_Real(fid, name[2:], data)
            elif is_kedge_value(name):
                iric.cg_iRIC_Write_Sol_KFace_Real(fid, name[2:], data)


def is_node_value(name: str) -> bool:
    return name.startswith('N_')


def is_cell_value(name: str) -> bool:
    return name.startswith('C_')


def is_iedge_value(name: str) -> bool:
    return name.startswith('I_')


def is_jedge_value(name: str) -> bool:
    return name.startswith('J_')


def is_kedge_value(name: str) -> bool:
    return name.startswith('K_')


def node_count(dimensions):
    if len(dimensions) == 2:
        return dimensions[0] * dimensions[1]
    elif len(dimensions) == 3:
        return dimensions[0] * dimensions[1] * dimensions[2]
    else:
        raise ValueError("Invalid number of dimensions")


def cell_count(dimensions):
    if len(dimensions) == 2:
        return (dimensions[0] - 1) * (dimensions[1] - 1)
    elif len(dimensions) == 3:
        return (dimensions[0] - 1) * (dimensions[1] - 1) * (dimensions[2] - 1)
    else:
        raise ValueError("Invalid number of dimensions")


def iedge_count(dimensions):
    if len(dimensions) == 2:
        return dimensions[0] * (dimensions[1] - 1)
    elif len(dimensions) == 3:
        return dimensions[0] * (dimensions[1] - 1) * (dimensions[2] - 1)
    else:
        raise ValueError("Invalid number of dimensions")


def jedge_count(dimensions):
    if len(dimensions) == 2:
        return (dimensions[0] - 1) * dimensions[1]
    elif len(dimensions) == 3:
        return (dimensions[0] - 1) * dimensions[1] * (dimensions[2] - 1)
    else:
        raise ValueError("Invalid number of dimensions")


def kedge_count(dimensions):
    if len(dimensions) == 3:
        return (dimensions[0] - 1) * (dimensions[1] - 1) * dimensions[2]
    else:
        raise ValueError("Invalid number of dimensions")


def node_index(i, j, k, dimensions):
    return i + j * dimensions[0] + k * dimensions[0] * dimensions[1]


def cell_index(i, j, k, dimensions):
    return i + j * (dimensions[0] - 1) + k * (dimensions[0] - 1) * (dimensions[1] - 1)


def iedge_index(i, j, k, dimensions):
    return i + j * dimensions[0] + k * dimensions[0] * (dimensions[1] - 1)


def jedge_index(i, j, k, dimensions):
    return i + j * (dimensions[0] - 1) + k * (dimensions[0] - 1) * dimensions[1]


def kedge_index(i, j, k, dimensions):
    return i + j * (dimensions[0] - 1) + k * (dimensions[0] - 1) * (dimensions[1] - 1)
