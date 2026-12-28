from iterative_annotation_studio.native_runtime import prepare_native_runtime


# Directly invoking a Conda environment's python.exe does not always perform
# the native-library setup done by ``conda activate``. Prime RDKit before Qt so
# the desktop entry point and the backend use the same reliable DLL order.
prepare_native_runtime(preload_rdkit=True)

from iterative_annotation_studio.main_window import main

if __name__ == '__main__':
    main()
