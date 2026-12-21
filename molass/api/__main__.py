import sys

from molass.api import find

if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        print('usage: python -m molass.api "what you want to do" [N]   (N: the number of entries, default 5)')
        sys.exit(2)
    n = int(args[-1]) if len(args) > 1 and args[-1].isdigit() else 5
    query = " ".join(args[:-1] if len(args) > 1 and args[-1].isdigit() else args)
    print(find(query, n))
