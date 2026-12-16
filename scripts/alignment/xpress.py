# B09 WP112c: presses Return in the windows of an X display until the given process id has ended or the time limit is over (the x11 device of plplot waits for a key after every page);
# usage: python3 -I xpress.py DISPLAY PID LIMIT_SECONDS      (Python standard library and libX11 through ctypes only)
# presses Return in the windows of an X display until the given process id has ended (stdlib + libX11 via ctypes)
import ctypes, ctypes.util, os, sys, time
display_name = sys.argv[1].encode(); pid = int(sys.argv[2]); limit = float(sys.argv[3])
x = ctypes.CDLL("libX11.so.6")
x.XOpenDisplay.restype = ctypes.c_void_p; x.XOpenDisplay.argtypes = [ctypes.c_char_p]
x.XDefaultRootWindow.restype = ctypes.c_ulong; x.XDefaultRootWindow.argtypes = [ctypes.c_void_p]
x.XKeysymToKeycode.restype = ctypes.c_ubyte; x.XKeysymToKeycode.argtypes = [ctypes.c_void_p, ctypes.c_ulong]
x.XQueryTree.argtypes = [ctypes.c_void_p, ctypes.c_ulong, ctypes.POINTER(ctypes.c_ulong), ctypes.POINTER(ctypes.c_ulong), ctypes.POINTER(ctypes.POINTER(ctypes.c_ulong)), ctypes.POINTER(ctypes.c_uint)]
x.XSendEvent.argtypes = [ctypes.c_void_p, ctypes.c_ulong, ctypes.c_int, ctypes.c_long, ctypes.c_void_p]
x.XFlush.argtypes = [ctypes.c_void_p]
x.XFree.argtypes = [ctypes.c_void_p]
x.XSync.argtypes = [ctypes.c_void_p, ctypes.c_int]
HANDLER = ctypes.CFUNCTYPE(ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p)
keep = HANDLER(lambda d, e: 0); x.XSetErrorHandler(keep)
class Key(ctypes.Structure):
    _fields_ = [("type", ctypes.c_int), ("serial", ctypes.c_ulong), ("send_event", ctypes.c_int), ("display", ctypes.c_void_p), ("window", ctypes.c_ulong), ("root", ctypes.c_ulong), ("subwindow", ctypes.c_ulong), ("time", ctypes.c_ulong), ("x", ctypes.c_int), ("y", ctypes.c_int), ("x_root", ctypes.c_int), ("y_root", ctypes.c_int), ("state", ctypes.c_uint), ("keycode", ctypes.c_uint), ("same_screen", ctypes.c_int)]
dpy = None
t0 = time.time()
while dpy is None and time.time() - t0 < limit:
    dpy = x.XOpenDisplay(display_name)
    if dpy is None: time.sleep(0.2)
if dpy is None: sys.exit(2)
root = x.XDefaultRootWindow(dpy); code = x.XKeysymToKeycode(dpy, 0xFF0D)
def alive():
    try: os.kill(pid, 0)
    except OSError: return False
    try:
        with open(f"/proc/{pid}/stat") as f: return f.read().split(")")[-1].split()[0] != "Z"
    except OSError: return False
while alive() and time.time() - t0 < limit:
    r = ctypes.c_ulong(); p = ctypes.c_ulong(); ch = ctypes.POINTER(ctypes.c_ulong)(); n = ctypes.c_uint()
    if x.XQueryTree(dpy, root, ctypes.byref(r), ctypes.byref(p), ctypes.byref(ch), ctypes.byref(n)):
        for i in range(n.value):
            ev = (ctypes.c_long * 24)(); k = ctypes.cast(ev, ctypes.POINTER(Key)).contents
            k.type = 2; k.send_event = 1; k.display = dpy; k.window = ch[i]; k.root = root; k.same_screen = 1; k.keycode = code
            x.XSendEvent(dpy, ch[i], 1, 1, ctypes.byref(ev))
        if n.value: x.XFree(ch)
    x.XFlush(dpy); x.XSync(dpy, 0); time.sleep(0.3)
