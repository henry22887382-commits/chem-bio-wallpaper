using System.Reflection;

namespace ChemBio.Core;

[AttributeUsage(AttributeTargets.Class, Inherited = false, AllowMultiple = false)]
public sealed class TreeModuleAttribute(int priority = 10) : Attribute
{
    public int Priority { get; init; } = priority;
}

public static class ModuleResolver
{
    public static TInterface Resolve<TInterface, TFallback>(params Assembly[] extraAssemblies)
        where TInterface : class
        where TFallback : class, TInterface, new()
    {
        var candidates = DiscoverCandidates<TInterface>(extraAssemblies);
        foreach (var candidate in candidates)
        {
            if (Activator.CreateInstance(candidate.Type) is TInterface instance)
            {
                return instance;
            }
        }

        return new TFallback();
    }

    public static IReadOnlyList<TInterface> ResolveAll<TInterface>(params Assembly[] extraAssemblies)
        where TInterface : class
    {
        var results = new List<TInterface>();
        foreach (var candidate in DiscoverCandidates<TInterface>(extraAssemblies))
        {
            if (Activator.CreateInstance(candidate.Type) is TInterface instance)
            {
                results.Add(instance);
            }
        }

        return results;
    }

    private static List<CandidateInfo> DiscoverCandidates<TInterface>(Assembly[] extraAssemblies)
        where TInterface : class
    {
        var assemblies = new HashSet<Assembly>(AppDomain.CurrentDomain.GetAssemblies())
        {
            typeof(TInterface).Assembly,
            typeof(ModuleResolver).Assembly
        };

        var entryAssembly = Assembly.GetEntryAssembly();
        if (entryAssembly is not null)
        {
            assemblies.Add(entryAssembly);
        }

        foreach (var extra in extraAssemblies)
        {
            if (extra is not null)
            {
                assemblies.Add(extra);
            }
        }

        var interfaceType = typeof(TInterface);
        var candidates = new List<CandidateInfo>();

        foreach (var assembly in assemblies)
        {
            Type[] types;
            try
            {
                types = assembly.GetTypes();
            }
            catch (ReflectionTypeLoadException ex)
            {
                types = ex.Types.Where(t => t is not null).Cast<Type>().ToArray();
            }

            foreach (var type in types)
            {
                if (type is null || type.IsAbstract || type.IsInterface || type.IsGenericTypeDefinition)
                {
                    continue;
                }

                if (!interfaceType.IsAssignableFrom(type))
                {
                    continue;
                }

                if (type.GetConstructor(Type.EmptyTypes) is null)
                {
                    continue;
                }

                var attr = type.GetCustomAttribute<TreeModuleAttribute>(inherit: false);
                bool isPlaceholder = IsPlaceholderNamespace(type.Namespace);
                int priority = attr?.Priority ?? 0;

                candidates.Add(new CandidateInfo(type, isPlaceholder, priority));
            }
        }

        candidates.Sort(static (a, b) =>
        {
            int placeholderCmp = a.IsPlaceholder.CompareTo(b.IsPlaceholder);
            if (placeholderCmp != 0)
            {
                return placeholderCmp;
            }

            int priorityCmp = b.Priority.CompareTo(a.Priority);
            if (priorityCmp != 0)
            {
                return priorityCmp;
            }

            return string.CompareOrdinal(a.Type.FullName, b.Type.FullName);
        });

        return candidates;
    }

    private static bool IsPlaceholderNamespace(string? ns)
    {
        if (string.IsNullOrEmpty(ns))
        {
            return false;
        }

        return ns.Equals("Placeholders", StringComparison.Ordinal) ||
               ns.EndsWith(".Placeholders", StringComparison.Ordinal) ||
               ns.Contains(".Placeholders.", StringComparison.Ordinal);
    }

    private readonly record struct CandidateInfo(Type Type, bool IsPlaceholder, int Priority);
}
