#ifndef FEMM_NATIVE_CHOLMOD_H
#define FEMM_NATIVE_CHOLMOD_H

#include <cholmod.h>

#ifdef XFEMM_MEX_ISOLATE_CHOLMOD
#include <cstdlib>
#include <dlfcn.h>
#include <link.h>
#include <memory>
#include <stdexcept>
#include <string>
#endif

namespace femm { namespace trace {

// MATLAB exports ILP64 BLAS/LAPACK symbols. A system CHOLMOD built for
// LP64 can otherwise bind to those symbols at load time and pass 32-bit
// dimensions to 64-bit routines. Load its entire dependency tree in a
// separate glibc namespace, even if PETSc already loaded another copy.
class Cholmod {
#ifdef XFEMM_MEX_ISOLATE_CHOLMOD
    static void *open()
    {
        const char *dir = std::getenv("CHOLMOD_LIBRARY_DIR");
        const auto path = (dir && *dir ? std::string(dir) + "/" : "") + "libcholmod.so";
        void *lib = dlmopen(LM_ID_NEWLM, path.c_str(), RTLD_NOW | RTLD_LOCAL);
        if (!lib) throw std::runtime_error(std::string("cannot isolate CHOLMOD: ") + dlerror());
        return lib;
    }

    std::unique_ptr<void, int (*)(void *)> library{open(), dlclose};

    template<typename T>
    T symbol(const char *name) const
    {
        void *fn = dlsym(library.get(), name);
        if (!fn) throw std::runtime_error(std::string("missing CHOLMOD symbol: ") + name);
        return reinterpret_cast<T>(fn);
    }

public:
    Cholmod()
    {
        int version[3]{};
        symbol<decltype(&cholmod_version)>("cholmod_version")(version);
        if (version[0] != CHOLMOD_MAIN_VERSION)
            throw std::runtime_error("CHOLMOD library and headers have different major versions");
    }

#define XFEMM_CHOLMOD_CALL(name) \
    decltype(&cholmod_##name) name = symbol<decltype(&cholmod_##name)>("cholmod_" #name)
#else
public:
#define XFEMM_CHOLMOD_CALL(name) static constexpr auto name = &cholmod_##name
#endif

    XFEMM_CHOLMOD_CALL(start);
    XFEMM_CHOLMOD_CALL(finish);
    XFEMM_CHOLMOD_CALL(analyze);
    XFEMM_CHOLMOD_CALL(copy_factor);
    XFEMM_CHOLMOD_CALL(factorize);
    XFEMM_CHOLMOD_CALL(solve);
    XFEMM_CHOLMOD_CALL(free_factor);
    XFEMM_CHOLMOD_CALL(free_dense);
#undef XFEMM_CHOLMOD_CALL
};

inline const Cholmod &cholmod()
{
    static const Cholmod api;
    return api;
}

}} // namespace femm::trace

#endif
