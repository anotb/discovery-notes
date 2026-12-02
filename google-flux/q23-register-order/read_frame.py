"""Read the Zenodo NumPy/pandas frames with an explicit list of pickle globals."""
from pathlib import Path
import pickle


class DataFrameReader(pickle.Unpickler):
    allowed = {
        'pandas.core.frame': {'DataFrame'},
        'pandas.core.internals.managers': {'BlockManager'},
        'pandas._libs.internals': {'_unpickle_block'},
        'pandas.core.indexes.base': {'_new_Index','Index'},
        'pandas.core.indexes.range': {'RangeIndex'},
        'numpy': {'dtype','ndarray'},
        'numpy._core.numeric': {'_frombuffer'},
        'numpy.core.numeric': {'_frombuffer'},
        'numpy._core.multiarray': {'_reconstruct','scalar'},
        'numpy.core.multiarray': {'_reconstruct','scalar'},
        'builtins': {'slice'},
    }

    def find_class(self, module, name):
        if name not in self.allowed.get(module, set()):
            raise pickle.UnpicklingError(f'Unsupported global {module}.{name}')
        return super().find_class(module, name)


def read_frame(path):
    with Path(path).open('rb') as f:
        frame = DataFrameReader(f).load()
    return frame


if __name__ == '__main__':
    import sys
    df=read_frame(sys.argv[1])
    print('rows',len(df),'columns',df.dtypes.to_dict())
    for k,v in df.iloc[0].items():
        print(k,type(v),getattr(v,'dtype',''),getattr(v,'shape',''),repr(v)[:300])
