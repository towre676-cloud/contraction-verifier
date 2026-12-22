"""Exact domain replay with independent certificate verification."""
from importlib import import_module

MODULES = ["nonlinear"]

def main():
    for name in MODULES:
        m = import_module("runtime." + name)
        for slug, request in m.examples().items():
            result = m.build(request)
            m.verify(request, result)
            print(slug, "verified")

if __name__ == "__main__":
    main()
