# Helping out

**The most useful thing you can send is a file that really broke.** Not one you
broke on purpose: real damage is what this tool still has to learn from.

- **It wasn't fixed, or was fixed wrong?** [Send a broken file](https://github.com/1five1/bitmend/issues/new?template=broken-file.yml).
  Everything there is public, so only send files anyone may see.
- **Found a bug, or want a new kind of file?** [Open an issue](https://github.com/1five1/bitmend/issues/new/choose)
  first, so nobody does the work twice.

## Changing the code

1. A healthy file must never change. That matters more than any repair.
2. A repair that can't be proven has to say so.
3. No other libraries. The program is plain Rust, and the website is the same code.
4. Say how you tested it: which files, how they were broken, and how many came
   back exactly right, before and after.

`cargo build --release` builds the program, and `sh website/build.sh` builds the website.

AI-written code is welcome. The same four rules apply.
