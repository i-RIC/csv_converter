def list_files(foldername):
    import os
    import re
    files = []
    for f in os.listdir(foldername):
        if os.path.isfile(os.path.join(foldername, f)):
            files.append(f)

    files.sort(key=lambda f: int(re.search(r'\d+', f).group()) if re.search(r'\d+', f) else 0)

    return files
