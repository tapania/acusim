#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include "project.hpp"

namespace {
PyObject* invoke(PyObject*,PyObject* args) {
    const char *action,*raw;
    int summary=0;
    if(!PyArg_ParseTuple(args,"ss|p",&action,&raw,&summary)) return nullptr;
    std::string result;
    auto* state=PyEval_SaveThread();
    try {
        result=acusim::execute(action,raw,summary);
    } catch (const std::exception& e) {
        PyEval_RestoreThread(state);
        PyErr_SetString(PyExc_ValueError,e.what());
        return nullptr;
    } catch (...) {
        PyEval_RestoreThread(state);
        PyErr_SetString(PyExc_RuntimeError,"unhandled native exception");
        return nullptr;
    }
    PyEval_RestoreThread(state);
    return PyUnicode_FromStringAndSize(result.data(),Py_ssize_t(result.size()));
}
PyMethodDef methods[]={{"run",invoke,METH_VARARGS,"Run a command on a JSON string without the GIL."},
                       {nullptr,nullptr,0,nullptr}};
PyModuleDef module={PyModuleDef_HEAD_INIT,"_native",nullptr,-1,methods,nullptr,nullptr,nullptr,nullptr};
}
PyMODINIT_FUNC PyInit__native() {return PyModule_Create(&module);}
