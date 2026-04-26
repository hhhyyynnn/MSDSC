import os.path
import torch
from torch.utils.data import ConcatDataset, Dataset
import scipy.io as sio
from scipy import sparse
import numpy as np
import pandas as pd
import sklearn.preprocessing as skp


def load_and_process_file(filename):
    with open(filename, 'r') as f:
        lines = f.readlines()

    lines = lines[1:]
    data = []
    for line in lines:
        row = line.strip().split('\t')
        data.append(row[1:])

    data = np.array(data, dtype=float).T

    return data


def load_data(args):
    data_X = []
    label_y = None

    if args.dataset == 'AML':
        data1 = load_and_process_file('./data/AML_Gene_Expression.txt')
        data2 = load_and_process_file('./data/AML_Methy_Expression.txt')
        data3 = load_and_process_file('./data/AML_Mirna_Expression.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'BIC':
        data1 = load_and_process_file('./data/BREAST_Gene_Expression.txt')
        data2 = load_and_process_file('./data/BREAST_Methy_Expression.txt')
        data3 = load_and_process_file('./data/BREAST_Mirna_Expression.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'BLCA':
        data1 = load_and_process_file('./data/BLCA_Gene_Expression.txt')
        data2 = load_and_process_file('./data/BLCA_Methy_Expression.txt')
        data3 = load_and_process_file('./data/BLCA_Mirna_Expression.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'COAD':
        data1 = load_and_process_file('./data/COLON_Gene_Expression.txt')
        data2 = load_and_process_file('./data/COLON_Methy_Expression.txt')
        data3 = load_and_process_file('./data/COLON_Mirna_Expression.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'GBM':
        data1 = load_and_process_file('./data/GLIO_Gene_Expression.txt')
        data2 = load_and_process_file('./data/GLIO_Methy_Expression.txt')
        data3 = load_and_process_file('./data/GLIO_Mirna_Expression.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'KIRC':
        data1 = load_and_process_file('./data/KIDNEY_Gene_Expression.txt')
        data2 = load_and_process_file('./data/KIDNEY_Methy_Expression.txt')
        data3 = load_and_process_file('./data/KIDNEY_Mirna_Expression.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'LIHC':
        data1 = load_and_process_file('./data/LIVER_Gene_Expression.txt')
        data2 = load_and_process_file('./data/LIVER_Methy_Expression.txt')
        data3 = load_and_process_file('./data/LIVER_Mirna_Expression.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'LUSC':
        data1 = load_and_process_file('./data/LUNG_Gene_Expression.txt')
        data2 = load_and_process_file('./data/LUNG_Methy_Expression.txt')
        data3 = load_and_process_file('./data/LUNG_Mirna_Expression.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'OV':
        data1 = load_and_process_file('./data/OVARIAN_Gene_Expression.txt')
        data2 = load_and_process_file('./data/OVARIAN_Methy_Expression.txt')
        data3 = load_and_process_file('./data/OVARIAN_Mirna_Expression.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'PAAD':
        data1 = load_and_process_file('./data/PAAD_Gene_Expression.txt')
        data2 = load_and_process_file('./data/PAAD_Methy_Expression.txt')
        data3 = load_and_process_file('./data/PAAD_Mirna_Expression.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'SKCM':
        data1 = load_and_process_file('./data/MELANOMA_Gene_Expression.txt')
        data2 = load_and_process_file('./data/MELANOMA_Methy_Expression.txt')
        data3 = load_and_process_file('./data/MELANOMA_Mirna_Expression.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'SARC':
        data1 = load_and_process_file('./data/SARCOMA_Gene_Expression.txt')
        data2 = load_and_process_file('./data/SARCOMA_Methy_Expression.txt')
        data3 = load_and_process_file('./data/SARCOMA_Mirna_Expression.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'META':
        data1 = load_and_process_file('./data/METABRIC_Gene_Expression.txt')
        data2 = load_and_process_file('./data/METABRIC_CNV.txt')
        data_X.append(data1)
        data_X.append(data2)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'ACC':
        data1 = load_and_process_file('./data/ACC_exp.txt')
        data2 = load_and_process_file('./data/ACC_methy.txt')
        data3 = load_and_process_file('./data/ACC_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'UVM':
        data1 = load_and_process_file('./data/UVM_exp.txt')
        data2 = load_and_process_file('./data/UVM_methy.txt')
        data3 = load_and_process_file('./data/UVM_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'CESC':
        data1 = load_and_process_file('./data/CESC_exp.txt')
        data2 = load_and_process_file('./data/CESC_methy.txt')
        data3 = load_and_process_file('./data/CESC_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values

    elif args.dataset == 'CHOL':
        data1 = load_and_process_file('./data/CHOL_exp.txt')
        data2 = load_and_process_file('./data/CHOL_methy.txt')
        data3 = load_and_process_file('./data/CHOL_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'DLBC':
        data1 = load_and_process_file('./data/DLBC_exp.txt')
        data2 = load_and_process_file('./data/DLBC_methy.txt')
        data3 = load_and_process_file('./data/DLBC_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'ESCA':
        data1 = load_and_process_file('./data/ESCA_exp.txt')
        data2 = load_and_process_file('./data/ESCA_methy.txt')
        data3 = load_and_process_file('./data/ESCA_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'HNSC':
        data1 = load_and_process_file('./data/HNSC_exp.txt')
        data2 = load_and_process_file('./data/HNSC_methy.txt')
        data3 = load_and_process_file('./data/HNSC_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'KICH':
        data1 = load_and_process_file('./data/KICH_exp.txt')
        data2 = load_and_process_file('./data/KICH_methy.txt')
        data3 = load_and_process_file('./data/KICH_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'LGG':
        data1 = load_and_process_file('./data/LGG_exp.txt')
        data2 = load_and_process_file('./data/LGG_methy.txt')
        data3 = load_and_process_file('./data/LGG_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'KIRP':
        data1 = load_and_process_file('./data/KIRP_exp.txt')
        data2 = load_and_process_file('./data/KIRP_methy.txt')
        data3 = load_and_process_file('./data/KIRP_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'LUAD':
        data1 = load_and_process_file('./data/LUAD_exp.txt')
        data2 = load_and_process_file('./data/LUAD_methy.txt')
        data3 = load_and_process_file('./data/LUAD_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'MESO':
        data1 = load_and_process_file('./data/MESO_exp.txt')
        data2 = load_and_process_file('./data/MESO_methy.txt')
        data3 = load_and_process_file('./data/MESO_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'PCPG':
        data1 = load_and_process_file('./data/PCPG_exp.txt')
        data2 = load_and_process_file('./data/PCPG_methy.txt')
        data3 = load_and_process_file('./data/PCPG_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'PRAD':
        data1 = load_and_process_file('./data/PRAD_exp.txt')
        data2 = load_and_process_file('./data/PRAD_methy.txt')
        data3 = load_and_process_file('./data/PRAD_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'READ':
        data1 = load_and_process_file('./data/READ_exp.txt')
        data2 = load_and_process_file('./data/READ_methy.txt')
        data3 = load_and_process_file('./data/READ_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'STAD':
        data1 = load_and_process_file('./data/STAD_exp.txt')
        data2 = load_and_process_file('./data/STAD_methy.txt')
        data3 = load_and_process_file('./data/STAD_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'TGCT':
        data1 = load_and_process_file('./data/TGCT_exp.txt')
        data2 = load_and_process_file('./data/TGCT_methy.txt')
        data3 = load_and_process_file('./data/TGCT_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'THCA':
        data1 = load_and_process_file('./data/THCA_exp.txt')
        data2 = load_and_process_file('./data/THCA_methy.txt')
        data3 = load_and_process_file('./data/THCA_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'THYM':
        data1 = load_and_process_file('./data/THYM_exp.txt')
        data2 = load_and_process_file('./data/THYM_methy.txt')
        data3 = load_and_process_file('./data/THYM_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'UCEC':
        data1 = load_and_process_file('./data/UCEC_exp.txt')
        data2 = load_and_process_file('./data/UCEC_methy.txt')
        data3 = load_and_process_file('./data/UCEC_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/LAB.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values
    elif args.dataset == 'UCS':
        data1 = load_and_process_file('./data/UCS_exp.txt')
        data2 = load_and_process_file('./data/UCS_methy.txt')
        data3 = load_and_process_file('./data/UCS_mirna.txt')
        data_X.append(data1)
        data_X.append(data2)
        data_X.append(data3)
        df = pd.read_excel('./data/BIC.xlsx', sheet_name='Sheet1', header=None)
        label_y = df.iloc[:, 0].astype(int).values



    else:
        raise 'Unknown Dataset'

    if args.data_norm == 'standard':
        for i in range(args.n_views):
            data_X[i] = skp.scale(data_X[i])
    elif args.data_norm == 'l2-norm':
        for i in range(args.n_views):
            data_X[i] = skp.normalize(data_X[i])
    elif args.data_norm == 'min-max':
        for i in range(args.n_views):
            data_X[i] = skp.minmax_scale(data_X[i])

    args.n_sample = data_X[0].shape[0]
    return data_X, label_y


def load_dataset(args):
    data, targets = load_data(args)
    dataset = IncompleteMultiviewDataset(args.n_views, data, targets, args.missing_rate)
    return dataset


class MultiviewDataset(torch.utils.data.Dataset):
    def __init__(self, n_views, data_X, label_y):
        super(MultiviewDataset, self).__init__()
        self.n_views = n_views
        self.data = data_X
        self.targets = label_y - np.min(label_y)

    def __len__(self):
        return self.data[0].shape[0]

    def __getitem__(self, idx):
        data = []
        for i in range(self.n_views):
            data.append(torch.tensor(self.data[i][idx].astype('float32')))
        label = torch.tensor(self.targets[idx], dtype=torch.long)
        return idx, data, label


import numpy as np
from numpy.random import randint
from sklearn.preprocessing import OneHotEncoder


class IncompleteMultiviewDataset(torch.utils.data.Dataset):
    def __init__(self, n_views, data_X, label_y, missing_rate):
        super(IncompleteMultiviewDataset, self).__init__()
        self.n_views = n_views
        self.data = data_X
        self.targets = label_y - np.min(label_y)

        self.missing_mask = torch.from_numpy(self._get_mask(n_views, self.data[0].shape[0], missing_rate)).bool()

    def __len__(self):
        return self.data[0].shape[0]

    def __getitem__(self, idx):
        data = []
        for i in range(self.n_views):
            data.append(torch.tensor(self.data[i][idx].astype('float32')))
        label = torch.tensor(self.targets[idx], dtype=torch.long)
        mask = self.missing_mask[idx]
        return idx, data, mask, label





    @staticmethod
    def _get_mask(view_num, alldata_len, missing_rate):

        full_matrix = np.ones((int(alldata_len * (1 - missing_rate)), view_num))

        alldata_len = alldata_len - int(alldata_len * (1 - missing_rate))
        if alldata_len != 0:
            one_rate = 1.0 - missing_rate
            if one_rate <= (0.9):
                enc = OneHotEncoder(categories=[range(view_num)])  # n_values=view_num
                view_preserve = enc.fit_transform(randint(0, view_num, size=(alldata_len, 1))).toarray()
                view_preserve = np.abs(view_preserve - 1)
                full_matrix = np.concatenate([view_preserve, full_matrix], axis=0)
                choice = np.random.choice(full_matrix.shape[0], size=full_matrix.shape[0], replace=False)
                matrix = full_matrix[choice]
                return matrix
            error = 1
            if one_rate == 1:
                matrix = randint(1, 2, size=(alldata_len, view_num))
                full_matrix = np.concatenate([matrix, full_matrix], axis=0)
                choice = np.random.choice(full_matrix.shape[0], size=full_matrix.shape[0], replace=False)
                matrix = full_matrix[choice]
                return matrix
            while error >= 0.005:
                enc = OneHotEncoder()  # n_values=view_num
                view_preserve = enc.fit_transform(randint(0, view_num, size=(alldata_len, 1))).toarray()
                one_num = view_num * alldata_len * one_rate - alldata_len
                ratio = one_num / (view_num * alldata_len)
                matrix_iter = (randint(0, 100, size=(alldata_len, view_num)) < int(ratio * 100)).astype(int)
                a = np.sum(((matrix_iter + view_preserve) > 1).astype(int))
                one_num_iter = one_num / (1 - a / one_num)
                ratio = one_num_iter / (view_num * alldata_len)
                matrix_iter = (randint(0, 100, size=(alldata_len, view_num)) < int(ratio * 100)).astype(int)
                matrix = ((matrix_iter + view_preserve) > 0).astype(int)
                ratio = np.sum(matrix) / (view_num * alldata_len)
                error = abs(one_rate - ratio)

            full_matrix = np.concatenate([matrix, full_matrix], axis=0)

        choice = np.random.choice(full_matrix.shape[0], size=full_matrix.shape[0], replace=False)
        matrix = full_matrix[choice]
        return matrix

class IncompleteDatasetSampler:
    def __init__(self, dataset: Dataset, seed: int = 0, drop_last: bool = False) -> None:
        self.dataset = dataset
        self.epoch = 0
        self.drop_last = drop_last
        self.seed = seed
        self.compelte_idx = torch.where(self.dataset.missing_mask.sum(dim=1) == self.dataset.n_views)[0]
        self.num_samples = self.compelte_idx.shape[0]

    def __iter__(self):
        g = torch.Generator()
        g.manual_seed(self.seed + self.epoch)

        indices = torch.randperm(self.num_samples, generator=g).tolist()

        indices = self.compelte_idx[indices].tolist()

        assert len(indices) == self.num_samples

        return iter(indices)

    def __len__(self):
        return self.num_samples

    def set_epoch(self, epoch: int):
        self.epoch = epoch


class DatasetWithIndex(Dataset):
    def __getitem__(self, idx):
        img, label = super(DatasetWithIndex, self).__getitem__(idx)
        return idx, img, label
